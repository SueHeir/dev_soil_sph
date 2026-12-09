//! 2-D flow past a circular cylinder at Re = 100 with Tafuni et al. (2018)
//! open Inlet/Outlet buffer zones and Newtonian WCSPH (Tait EOS + Marrone
//! delta-SPH + Morris laminar viscosity + Adami no-slip cylinder wall).
//!
//! Validates time-averaged drag coefficient C_D and von Karman vortex-shedding
//! Strouhal number St = f_s D / U_inf against Tafuni et al. (2018) CMAME 342:604
//! (Tables 1-2, and the Liu 1998 / Calhoun 2002 / Marrone 2013 values they tabulate).
//!
//! Run:
//!   cargo run --release --example bench_cylinder_re100 -- examples/bench_cylinder_re100/config.toml
//!   mpirun -np 4 target/release/examples/bench_cylinder_re100 examples/bench_cylinder_re100/config.toml

use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::time::Instant;

use soil_sph_core::prelude::*;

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

fn cfg_usize(config: &Config, section: &str, key: &str, default: usize) -> usize {
    config
        .table
        .get(section)
        .and_then(|v| v.as_table())
        .and_then(|t| t.get(key))
        .and_then(|v| v.as_integer())
        .map(|i| i.max(1) as usize)
        .unwrap_or(default)
}

struct CylinderParams {
    diameter: f64,
    u_inf: f64,
    rho0: f64,
    spacing: f64,
    h_factor: f64,
    x_inlet: f64,
    x_outlet: f64,
    buffer_layers: usize,
    z_min: f64,
    z_max: f64,
    p_bg: f64,
    perturb_amp: f64,
    sample_every: usize,
    t_avg_start: f64,
    out_dir: String,
    start_instant: Instant,
}

struct ForceHistory {
    step: usize,
    samples: Vec<(f64, f64, f64)>, // (t, cd, cl)
}

fn owns_position(domain: &Domain, pos: &[f64; 3]) -> bool {
    (0..3).all(|d| pos[d] >= domain.sub_domain_low[d] && pos[d] < domain.sub_domain_high[d])
}

/// Custom setup system: fills the open channel + inlet/outlet buffers + hollow
/// 3-layer no-slip circular cylinder on a regular lattice, deterministic across
/// 1/2/4 MPI ranks.
fn insert_cylinder_channel(
    domain: Res<Domain>,
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    table: Res<SphMaterialTable>,
    params: Res<CylinderParams>,
) {
    let mat_idx = table.index_of("fluid").expect("fluid material in [[sph.fluids]]");
    let model = *table.model(mat_idx);
    let dx = params.spacing;
    let h = params.h_factor * dx;
    let r_cyl = 0.5 * params.diameter;
    let r_inner = (r_cyl - 3.2 * dx).max(0.0);
    let buf_len = params.buffer_layers as f64 * dx;

    let x_start = params.x_inlet - buf_len;
    let x_end = params.x_outlet + buf_len;
    let nx = ((x_end - x_start) / dx).round() as usize;
    let nz = ((params.z_max - params.z_min) / dx).round() as usize;
    let y_mid = 0.5 * (domain.boundaries_low[1] + domain.boundaries_high[1]);

    let rho0 = params.rho0;
    let mass = rho0 * dx * dx * dx;
    let p0 = model.eos_pressure(rho0);

    // Pass 1: count exact global particle count (deterministic across ranks).
    let mut total_points: u64 = 0;
    for ix in 0..nx {
        let x = x_start + (ix as f64 + 0.5) * dx;
        for iz in 0..nz {
            let z = params.z_min + (iz as f64 + 0.5) * dx;
            let r = (x * x + z * z).sqrt();
            if r < r_inner {
                continue;
            }
            total_points += 1;
        }
    }

    let global_natoms = atoms.natoms() + total_points;
    let mut tag = atoms.natoms() as u32;
    let d = params.diameter;

    for ix in 0..nx {
        let x = x_start + (ix as f64 + 0.5) * dx;
        for iz in 0..nz {
            let z = params.z_min + (iz as f64 + 0.5) * dx;
            let r = (x * x + z * z).sqrt();
            if r < r_inner {
                continue;
            }
            tag += 1;
            let pos = [x, y_mid, z];
            if !owns_position(&domain, &pos) {
                continue;
            }
            let is_cyl = r <= r_cyl;
            let vel = if is_cyl {
                [0.0, 0.0, 0.0]
            } else {
                // Small localized asymmetric wake seed behind the cylinder to
                // break top/bottom symmetry immediately without biasing C_D or St.
                let dx_w = x - 1.5 * d;
                let vz = params.perturb_amp
                    * params.u_inf
                    * (-(dx_w * dx_w + z * z) / (2.0 * d * d)).exp();
                [params.u_inf, 0.0, vz]
            };

            ParticleStore::new(&mut atoms, &registry)
                .push_default_local(global_natoms)
                .expect("cylinder lattice insert");
            let idx = atoms.len() - 1;
            atoms.tag[idx] = tag;
            atoms.origin_index[idx] = 0;
            atoms.cutoff_radius[idx] = h;
            atoms.image[idx] = [0, 0, 0];
            atoms.is_ghost[idx] = false;
            atoms.pos[idx] = pos;
            atoms.vel[idx] = vel;
            atoms.force[idx] = [0.0; 3];
            atoms.mass[idx] = mass;
            atoms.inv_mass[idx] = 1.0 / mass;
            atoms.atom_type[idx] = mat_idx as u32;

            let mut sph = registry.expect_mut::<SphAtom>("insert_cylinder_channel");
            sph.h[idx] = h;
            sph.density[idx] = rho0;
            sph.pressure[idx] = p0;
            sph.dev_stress[idx] = [0.0; 6];
            sph.dev_stress_elastic[idx] = [0.0; 6];
            sph.temperature[idx] = 0.0;
            sph.velgrad[idx] = [0.0; 9];
            sph.drho_dt[idx] = 0.0;
            sph.lap_t[idx] = 0.0;
            sph.particle_mass[idx] = mass;
            sph.is_boundary[idx] = if is_cyl { 1.0 } else { 0.0 };
            sph.boundary_vel[idx] = [0.0; 3];
            sph.boundary_acc[idx] = [0.0; 3];
            sph.rigid_body_id[idx] = 0.0;
            sph.rigid_body_offset[idx] = [0.0; 3];
            sph.bnd_w_sum[idx] = 0.0;
            sph.bnd_p_num[idx] = 0.0;
            sph.bnd_s_num[idx] = [0.0; 6];
            sph.bnd_v_num[idx] = [0.0; 3];
            sph.bnd_visc_vel[idx] = [0.0; 3];
            sph.grad_rho[idx] = [0.0; 3];
            sph.grad_rho_next[idx] = [0.0; 3];
            sph.grad_rho_valid[idx] = 0.0;
            sph.grad_rho_valid_next[idx] = 0.0;
            sph.open_boundary_id[idx] = 0.0;
        }
    }
    atoms.set_global_natoms(global_natoms);
}

/// Samples hydrodynamic drag and lift on the circular cylinder in `PostForce`
/// BEFORE `sph_freeze` zeroes boundary forces.
fn sample_cylinder_forces(
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    comm: Res<CommResource>,
    params: Res<CylinderParams>,
    mut hist: ResMut<ForceHistory>,
) {
    hist.step += 1;
    if !hist.step.is_multiple_of(params.sample_every) {
        return;
    }

    let sph = registry.expect::<SphAtom>("sample_cylinder_forces");
    let nlocal = atoms.nlocal() as usize;
    let mut fx_local = 0.0f64;
    let mut fz_local = 0.0f64;
    for i in 0..nlocal {
        if sph.is_boundary[i] > 0.5 {
            fx_local += atoms.force[i][0];
            fz_local += atoms.force[i][2];
        }
    }

    let fx = if comm.size() > 1 {
        comm.all_reduce_sum_f64(fx_local)
    } else {
        fx_local
    };
    let fz = if comm.size() > 1 {
        comm.all_reduce_sum_f64(fz_local)
    } else {
        fz_local
    };

    if comm.rank() == 0 {
        let t = hist.step as f64 * atoms.dt;
        let q_dyn = 0.5 * params.rho0 * params.u_inf * params.u_inf * params.diameter * params.spacing;
        let cd = fx / q_dyn;
        let cl = fz / q_dyn;
        hist.samples.push((t, cd, cl));
        // Every sample also goes to stdout so a wall-clock-capped run still
        // leaves a complete force history up to the cap (grep '^HIST,').
        println!("HIST,{:.6},{:.8e},{:.8e}", t, cd, cl);
        if hist.samples.len().is_multiple_of(50) {
            let elapsed = params.start_instant.elapsed().as_secs_f64();
            println!(
                "  step={:6}  t={:6.2} s  C_D={:+.4}  C_L={:+.4}  wall={:.1}s",
                hist.step, t, cd, cl, elapsed
            );
        }
    }
}

fn main() {
    let mut app = App::new();
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphOpenBoundaryPlugin);

    // Read cylinder parameters after InputPlugin has loaded Config.
    let setup_params = |config: Res<Config>, mut params: ResMut<CylinderParams>| {
        params.diameter = cfg_f64(&config, "cylinder", "diameter", 1.0);
        params.u_inf = cfg_f64(&config, "cylinder", "u_inf", 1.0);
        params.rho0 = cfg_f64(&config, "cylinder", "rho0", 1.0);
        params.spacing = cfg_f64(&config, "cylinder", "spacing", 0.0625);
        params.h_factor = cfg_f64(&config, "cylinder", "h_factor", 1.3);
        params.x_inlet = cfg_f64(&config, "cylinder", "x_inlet", -3.5);
        params.x_outlet = cfg_f64(&config, "cylinder", "x_outlet", 11.5);
        params.buffer_layers = cfg_usize(&config, "cylinder", "buffer_layers", 4);
        params.z_min = cfg_f64(&config, "cylinder", "z_min", -5.0);
        params.z_max = cfg_f64(&config, "cylinder", "z_max", 5.0);
        params.p_bg = cfg_f64(&config, "cylinder", "p_background", 2.0);
        params.perturb_amp = cfg_f64(&config, "cylinder", "perturb_amp", 0.05);
        params.sample_every = cfg_usize(&config, "cylinder", "sample_every", 25);
        params.t_avg_start = cfg_f64(&config, "cylinder", "t_avg_start", 30.0);
        params.out_dir = cfg_str(&config, "cylinder", "out_dir")
            .unwrap_or_else(|| "examples/bench_cylinder_re100/out".to_string());
    };

    app.add_resource(CylinderParams {
        diameter: 1.0,
        u_inf: 1.0,
        rho0: 1.0,
        spacing: 0.0625,
        h_factor: 1.3,
        x_inlet: -3.5,
        x_outlet: 11.5,
        buffer_layers: 4,
        z_min: -5.0,
        z_max: 5.0,
        p_bg: 2.0,
        perturb_amp: 0.05,
        sample_every: 25,
        t_avg_start: 30.0,
        out_dir: "examples/bench_cylinder_re100/out".to_string(),
        start_instant: Instant::now(),
    });
    app.add_resource(ForceHistory {
        step: 0,
        samples: Vec::new(),
    });

    app.add_setup_system(
        setup_params.label("cyl_params").after("domain_read_input"),
        ScheduleSetupSet::Setup,
    );
    app.add_setup_system(
        insert_cylinder_channel.after("cyl_params"),
        ScheduleSetupSet::Setup,
    );
    app.add_update_system(
        sample_cylinder_forces.before("sph_freeze"),
        ParticleSimScheduleSet::PostForce,
    );

    let verdict_ok = std::rc::Rc::new(std::cell::Cell::new(true));
    let verdict_slot = std::rc::Rc::clone(&verdict_ok);

    app.add_cleanup_with_app(move |app| {
        let atoms = app.get_resource_ref::<Atom>().expect("Atom");
        let reg = app
            .get_resource_ref::<AtomDataRegistry>()
            .expect("AtomDataRegistry");
        let sph = reg.expect::<SphAtom>("cylinder cleanup");
        let comm = app.get_resource_ref::<CommResource>().expect("CommResource");
        let ob = app
            .get_resource_ref::<SphOpenBoundaries>()
            .expect("SphOpenBoundaries");
        let params = app
            .get_resource_ref::<CylinderParams>()
            .expect("CylinderParams");
        let hist = app
            .get_resource_ref::<ForceHistory>()
            .expect("ForceHistory");

        let out_dir = PathBuf::from(&params.out_dir);
        fs::create_dir_all(&out_dir).expect("create out_dir");

        // Write per-rank wake snapshot for plotting.
        let snap_path = out_dir.join(format!("wake_snapshot_r{}.csv", comm.rank()));
        let mut w_snap = BufWriter::new(File::create(snap_path).expect("wake_snapshot"));
        writeln!(w_snap, "x,z,vx,vz,p,is_boundary,open_boundary_id").unwrap();
        for i in 0..atoms.nlocal() as usize {
            writeln!(
                w_snap,
                "{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.1},{:.1}",
                atoms.pos[i][0],
                atoms.pos[i][2],
                atoms.vel[i][0],
                atoms.vel[i][2],
                sph.pressure[i],
                sph.is_boundary[i],
                sph.open_boundary_id[i]
            )
            .unwrap();
        }

        if comm.rank() != 0 {
            return;
        }

        // Write force history CSV.
        let hist_path = out_dir.join("force_history.csv");
        let mut w_hist = BufWriter::new(File::create(hist_path).expect("force_history.csv"));
        writeln!(w_hist, "t,cd,cl").unwrap();
        for &(t, cd, cl) in &hist.samples {
            writeln!(w_hist, "{t:.6e},{cd:.8e},{cl:.8e}").unwrap();
        }

        // Analyze saturated window t >= t_avg_start.
        let win: Vec<(f64, f64, f64)> = hist
            .samples
            .iter()
            .copied()
            .filter(|&(t, _, _)| t >= params.t_avg_start)
            .collect();

        let n_win = win.len().max(1) as f64;
        let cd_mean = win.iter().map(|&(_, cd, _)| cd).sum::<f64>() / n_win;
        let cl_mean = win.iter().map(|&(_, _, cl)| cl).sum::<f64>() / n_win;
        let cl_rms = (win
            .iter()
            .map(|&(_, _, cl)| (cl - cl_mean).powi(2))
            .sum::<f64>()
            / n_win)
            .sqrt();
        let cl_max = win
            .iter()
            .map(|&(_, _, cl)| (cl - cl_mean).abs())
            .fold(0.0f64, f64::max);

        // Estimate shedding frequency from upward mean-crossings of C_L(t).
        let mut crossings: Vec<f64> = Vec::new();
        for pair in win.windows(2) {
            let (t0, _, c0) = pair[0];
            let (t1, _, c1) = pair[1];
            let y0 = c0 - cl_mean;
            let y1 = c1 - cl_mean;
            if y0 <= 0.0 && y1 > 0.0 {
                let frac = -y0 / (y1 - y0);
                crossings.push(t0 + frac * (t1 - t0));
            }
        }
        let (st, n_cycles) = if crossings.len() >= 2 {
            let n_cyc = crossings.len() - 1;
            let avg_period = (crossings[crossings.len() - 1] - crossings[0]) / n_cyc as f64;
            let freq = 1.0 / avg_period;
            (freq * params.diameter / params.u_inf, n_cyc)
        } else {
            (0.0, 0)
        };

        let total_spawned: u64 = ob.zones.iter().map(|z| z.total_spawned).sum();
        let total_removed: u64 = ob.zones.iter().map(|z| z.total_removed).sum();
        let wall_s = params.start_instant.elapsed().as_secs_f64();

        println!("bench_cylinder_re100:");
        println!("  n_ranks:        {}", comm.size());
        println!("  natoms_final:   {}", atoms.natoms());
        println!("  total_spawned:  {}", total_spawned);
        println!("  total_removed:  {}", total_removed);
        println!("  cd_mean:        {:.6}", cd_mean);
        println!("  cl_rms:         {:.6}", cl_rms);
        println!("  cl_max:         {:.6}", cl_max);
        println!("  strouhal:       {:.6}", st);
        println!("  shedding_cycles:{}", n_cycles);
        println!("  wall_secs:      {:.2}", wall_s);

        // A priori literature pass bands for 2-D Re=100 cylinder (periodic images 10 D apart):
        // Tafuni et al. (2018) CMAME 342:604, Table 1: St = 0.177 (their SPH), with
        // Liu et al. (1998) 0.165, Calhoun (2002) 0.175, Marrone et al. (2013) 0.168,
        // Vacondio et al. (2013) 0.175. C_D (Tafuni give no Re=100 value in text):
        // Liu et al. (1998) 1.35, Calhoun (2002) 1.33. See README for provenance.
        let pass = (1.20..=1.65).contains(&cd_mean)
            && (0.145..=0.185).contains(&st)
            && cl_rms >= 0.05
            && n_cycles >= 3
            && total_spawned > 0
            && total_removed > 0;
        verdict_slot.set(pass);
        println!("VERDICT: {}", if pass { "PASS" } else { "FAIL" });
    });

    app.start();

    if !verdict_ok.get() {
        std::process::exit(1);
    }
}
