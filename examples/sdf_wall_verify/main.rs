//! STL / signed-distance-field solid wall verification driver for
//! `soil_sph_sdf_wall`, run through the full SPH app (insertion, neighbour
//! lists, Velocity Verlet, MPI decomposition) with MPI-reduced metrics.
//!
//! Cases (`[verify] case = ...`):
//! - `plane_bounce`  — isolated particles (kernel support `2h < Δ`, so no SPH
//!   pair forces) fired at an STL floor; analytic elastic spring contact:
//!   max penetration `v0/√k`, exit velocity `+v0`.
//! - `sphere_bounce` — the same particles fired at a sphere, either an STL
//!   icosphere (`shape = "stl"`) or the analytic `Sphere`; `mpi_invariance.py`
//!   compares the two (parity) and checks elastic energy conservation.
//! - `fluid_rest`    — a WCSPH water column resting on an STL floor with no
//!   boundary particles; time-averaged wall reaction must equal the weight.
//!
//! Run:
//!   cargo run --release --example sdf_wall_verify -- --write-stl <dir>
//!   cargo run --release --features mpi_backend --example sdf_wall_verify -- <config.toml>

use field_geom::{box_mesh, icosphere_mesh, to_binary_stl};
use soil_sph_core::prelude::*;
use soil_sph_sdf_wall::{SdfWalls, SphSdfWallPlugin};

fn cfg_str(config: &Config, section: &str, key: &str) -> Option<String> {
    config
        .table
        .get(section)
        .and_then(|v| v.as_table())
        .and_then(|t| t.get(key))
        .and_then(|v| v.as_str())
        .map(|s| s.to_string())
}

fn cfg_f64(config: &Config, section: &str, key: &str, default: f64) -> f64 {
    config
        .table
        .get(section)
        .and_then(|v| v.as_table())
        .and_then(|t| t.get(key))
        .and_then(|v| v.as_float().or_else(|| v.as_integer().map(|i| i as f64)))
        .unwrap_or(default)
}

/// Write the verification geometry as binary STL: a floor slab with top face
/// `z = 0`, and a subdivision-4 icosphere (5120 facets, centre
/// `(0.08, 0.08, 0)`, `R = 0.05`).
fn write_stl(dir: &str) {
    std::fs::create_dir_all(dir).expect("create STL dir");
    let floor = box_mesh([-1.0, -1.0, -0.04], [1.0, 1.0, 0.0]);
    std::fs::write(format!("{dir}/floor.stl"), to_binary_stl(&floor, "floor")).unwrap();
    let ball = icosphere_mesh([0.08, 0.08, 0.0], 0.05, 4);
    std::fs::write(format!("{dir}/sphere_s4.stl"), to_binary_stl(&ball, "sphere_s4")).unwrap();
    println!("wrote {dir}/floor.stl and {dir}/sphere_s4.stl");
}

/// Snapshot of body 0's impulse at the start of the averaging window.
#[derive(Default)]
struct AvgWindow {
    t_start: f64,
    impulse0: Option<[f64; 3]>,
    t0: f64,
}

fn record_window(walls: Res<SdfWalls>, mut win: ResMut<AvgWindow>) {
    if win.impulse0.is_none() && !walls.stats.is_empty() && walls.time >= win.t_start {
        win.impulse0 = Some(walls.stats[0].impulse);
        win.t0 = walls.time;
    }
}

struct Metrics {
    is_root: bool,
    case_name: String,
    n_free: usize,
    total_mass: f64,
    p: [f64; 3],
    sum_ke: f64,
    min_vz: f64,
    max_vz: f64,
    max_speed: f64,
    min_distance: f64,
    impulse: [f64; 3],
    avg_force_z: f64,
    weight: f64,
    k: f64,
    r0: f64,
    v0: f64,
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() >= 3 && args[1] == "--write-stl" {
        write_stl(&args[2]);
        return;
    }

    let mut app = App::new();
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin)
        .add_plugins(SphSdfWallPlugin);

    let t_avg = {
        let config = app.get_resource_ref::<Config>().expect("Config");
        cfg_f64(&config, "verify", "avg_start_time", f64::INFINITY)
    };
    app.add_resource(AvgWindow { t_start: t_avg, ..Default::default() });
    app.add_update_system(record_window, ParticleSimScheduleSet::PostFinalIntegration);

    let out = std::rc::Rc::new(std::cell::RefCell::new(None::<Metrics>));
    let slot = std::rc::Rc::clone(&out);

    app.add_cleanup_with_app(move |app| {
        let atoms = app.get_resource_ref::<Atom>().expect("Atom");
        let reg = app.get_resource_ref::<AtomDataRegistry>().expect("registry");
        let sph = reg.expect::<SphAtom>("sdf_wall_verify cleanup");
        let config = app.get_resource_ref::<Config>().expect("Config");
        let comm = app.get_resource_ref::<CommResource>().expect("CommResource");
        let walls = app.get_resource_ref::<SdfWalls>().expect("SdfWalls");
        let win = app.get_resource_ref::<AvgWindow>().expect("AvgWindow");
        let gravity = app.get_resource_ref::<SphGravity>().expect("SphGravity");

        let case_name = cfg_str(&config, "verify", "case").expect("[verify] case");
        let v0 = cfg_f64(&config, "verify", "v0", 0.0);
        let body = &walls.bodies[0];

        let mut n_free = 0usize;
        let mut total_mass = 0.0;
        let mut p = [0.0f64; 3];
        let mut sum_ke = 0.0;
        let mut min_vz = f64::INFINITY;
        let mut max_vz = f64::NEG_INFINITY;
        let mut max_speed = 0.0f64;
        for i in 0..atoms.nlocal() as usize {
            if sph.is_boundary[i] > 0.5 {
                continue;
            }
            let m = sph.particle_mass[i];
            let v = atoms.vel[i];
            n_free += 1;
            total_mass += m;
            for d in 0..3 {
                p[d] += m * v[d];
            }
            let s2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
            sum_ke += 0.5 * m * s2;
            min_vz = min_vz.min(v[2]);
            max_vz = max_vz.max(v[2]);
            max_speed = max_speed.max(s2.sqrt());
        }
        let st = walls.stats[0];
        let mut min_distance = st.min_distance;
        let mut impulse = st.impulse;
        let t_end = walls.time;
        let (mut win_jz, win_t) = match win.impulse0 {
            Some(j0) => (st.impulse[2] - j0[2], t_end - win.t0),
            None => (0.0, 0.0),
        };

        let is_root = comm.rank() == 0;
        if comm.size() > 1 {
            n_free = comm.all_reduce_sum_f64(n_free as f64).round() as usize;
            total_mass = comm.all_reduce_sum_f64(total_mass);
            for d in 0..3 {
                p[d] = comm.all_reduce_sum_f64(p[d]);
                impulse[d] = comm.all_reduce_sum_f64(impulse[d]);
            }
            sum_ke = comm.all_reduce_sum_f64(sum_ke);
            min_vz = comm.all_reduce_min_f64(min_vz);
            max_vz = -comm.all_reduce_min_f64(-max_vz);
            max_speed = -comm.all_reduce_min_f64(-max_speed);
            min_distance = comm.all_reduce_min_f64(min_distance);
            win_jz = comm.all_reduce_sum_f64(win_jz);
        }
        let g = gravity.g;
        let weight = total_mass * (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt();
        let avg_force_z = if win_t > 0.0 { win_jz / win_t } else { 0.0 };

        *slot.borrow_mut() = Some(Metrics {
            is_root,
            case_name,
            n_free,
            total_mass,
            p,
            sum_ke,
            min_vz,
            max_vz,
            max_speed,
            min_distance,
            impulse,
            avg_force_z,
            weight,
            k: body.law.stiffness,
            r0: body.law.cutoff,
            v0,
        });
    });

    app.start();

    let m = out.borrow_mut().take().expect("cleanup must run");
    if !m.is_root {
        return;
    }
    println!("METRIC case={}", m.case_name);
    println!("METRIC n_free={}", m.n_free);
    println!("METRIC total_mass={:.12e}", m.total_mass);
    println!("METRIC px={:.12e}", m.p[0]);
    println!("METRIC py={:.12e}", m.p[1]);
    println!("METRIC pz={:.12e}", m.p[2]);
    println!("METRIC sum_ke={:.12e}", m.sum_ke);
    println!("METRIC min_vz={:.12e}", m.min_vz);
    println!("METRIC max_vz={:.12e}", m.max_vz);
    println!("METRIC max_speed={:.12e}", m.max_speed);
    println!("METRIC min_distance={:.12e}", m.min_distance);
    println!("METRIC jx={:.12e}", m.impulse[0]);
    println!("METRIC jy={:.12e}", m.impulse[1]);
    println!("METRIC jz={:.12e}", m.impulse[2]);
    println!("METRIC avg_force_z={:.12e}", m.avg_force_z);
    println!("METRIC weight={:.12e}", m.weight);

    let ke0 = 0.5 * m.total_mass * m.v0 * m.v0;
    let (pass, detail) = match m.case_name.as_str() {
        "plane_bounce" => {
            // Elastic linear spring: penetration v0/√k below r0, exit +v0.
            let pen = m.r0 - m.min_distance;
            let pen_exact = m.v0 / m.k.sqrt();
            let pen_err = (pen - pen_exact).abs() / pen_exact;
            let vz_err = (m.min_vz - m.v0).abs().max((m.max_vz - m.v0).abs()) / m.v0;
            println!("METRIC pen_rel_err={pen_err:.12e}");
            println!("METRIC vz_rel_err={vz_err:.12e}");
            (
                pen_err < 5.0e-3 && vz_err < 1.0e-6,
                format!("penetration rel err {pen_err:.3e} (<5e-3), exit vz rel err {vz_err:.3e} (<1e-6)"),
            )
        }
        "sphere_bounce" => {
            let ke_err = (m.sum_ke - ke0).abs() / ke0;
            println!("METRIC ke_rel_err={ke_err:.12e}");
            (ke_err < 1.0e-4, format!("kinetic energy rel err {ke_err:.3e} (<1e-4)"))
        }
        "fluid_rest" => {
            // Gravity is −z, so the fluid presses the floor in −z: the
            // reaction on the wall is −weight.
            let ratio = -m.avg_force_z / m.weight;
            println!("METRIC reaction_over_weight={ratio:.12e}");
            (
                (ratio - 1.0).abs() < 0.01 && m.min_distance > 0.0,
                format!("time-avg reaction/weight {ratio:.5} (|·−1|<0.01), min φ {:.3e} m (>0)", m.min_distance),
            )
        }
        other => panic!("unknown verify case: {other}"),
    };
    if !pass {
        eprintln!("FAIL: sdf_wall_verify '{}': {detail}", m.case_name);
        std::process::exit(1);
    }
    println!("PASS: sdf_wall_verify '{}': {detail}", m.case_name);
}
