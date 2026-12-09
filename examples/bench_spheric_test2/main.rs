//! SPHERIC Benchmark Test #2 (Kleefsman et al. 2005, J. Comput. Phys. 206:363–393 /
//! MARIN 3-D dam-break wave impact on a box obstacle) using `soil_sph_constitutive`
//! Newtonian WCSPH (Tait EOS + Marrone δ-SPH + Morris viscosity + Adami boundaries).
//!
//! 1:1 physical geometry (SPHERIC `test_case_2_v1p1.pdf`, Figs. 6 & 7):
//! - Tank interior: `x ∈ [0, 3.220] m`, `y ∈ [0, 1.000] m`, `z ∈ [0, 1.000] m` (open roof)
//! - Initial water column: `x ∈ [1.992, 3.220] m` (`1.228 m`), `y ∈ [0, 1.000] m`,
//!   `z ∈ [0, 0.550] m` (hydrostatic Tait initialization)
//! - Box obstacle: `x ∈ [0.6635, 0.8245] m` (`0.161 m`, centered at `x = 0.744 m`),
//!   `y ∈ [0.2985, 0.7015] m` (`0.403 m`, centered at `y = 0.500 m`),
//!   `z ∈ [0, 0.161] m` (`0.161 m`)
//! - Wave height gauges `H1–H4` along centerline `y = 0.500 m`:
//!   - `H1`: `x = 0.496 m` (behind box)
//!   - `H2`: `x = 0.992 m` (in front of box)
//!   - `H3`: `x = 1.488 m` (between box and gate)
//!   - `H4`: `x = 2.638 m` (inside reservoir)
//! - Impact pressure sensors `P1–P8` on box (`y = 0.4745 m`, `0.176 m` from box side):
//!   - Front face (`x = 0.8245 m`): `P1..P4` at `z = 0.021, 0.061, 0.101, 0.141 m`
//!   - Top face (`z = 0.161 m`): `P5..P8` at `x = 0.8035, 0.7635, 0.7235, 0.6835 m`
//!
//! Run:
//!   cargo run --release --features mpi_backend --example bench_spheric_test2 -- \
//!       examples/bench_spheric_test2/config_coarse.toml

use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::Instant;

use soil_sph_core::prelude::*;
use soil_sph_core::soil_sph_kernel::Kernel;

const KERNEL: Kernel = Kernel::Dim3;

/// Wave-gauge `(x, y)` positions [m] (Kleefsman 2005 Fig. 1 / SPHERIC Fig. 6).
const H_GAUGES: [[f64; 2]; 4] = [
    [0.496, 0.500], // H1: behind box
    [0.992, 0.500], // H2: just in front of box
    [1.488, 0.500], // H3: between box and gate
    [2.638, 0.500], // H4: inside reservoir
];

/// Impact pressure sensor `(x, y, z)` positions [m] (SPHERIC Fig. 7).
/// `y = 0.2985 + 0.176 = 0.4745 m` (0.176 m from the `y = 0.2985 m` box edge).
const P_SENSORS: [[f64; 3]; 8] = [
    [0.8245, 0.4745, 0.021], // P1: front face, bottom
    [0.8245, 0.4745, 0.061], // P2: front face, lower-mid
    [0.8245, 0.4745, 0.101], // P3: front face, upper-mid
    [0.8245, 0.4745, 0.141], // P4: front face, top
    [0.8035, 0.4745, 0.161], // P5: roof, front edge
    [0.7635, 0.4745, 0.161], // P6: roof, front-mid
    [0.7235, 0.4745, 0.161], // P7: roof, rear-mid
    [0.6835, 0.4745, 0.161], // P8: roof, rear edge
];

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

fn fluid_spacing_and_h(config: &Config) -> (f64, f64) {
    let Some(inserts) = config
        .table
        .get("sph")
        .and_then(|v| v.as_table())
        .and_then(|sph| sph.get("insert"))
        .and_then(|v| v.as_array())
    else {
        return (0.05, 0.065);
    };
    for ins in inserts {
        let Some(t) = ins.as_table() else { continue };
        if t.get("frozen").and_then(|v| v.as_bool()) == Some(true) {
            continue;
        }
        let spacing = t
            .get("spacing")
            .and_then(|v| v.as_float().or_else(|| v.as_integer().map(|i| i as f64)))
            .unwrap_or(0.05);
        let h_factor = t
            .get("h_factor")
            .and_then(|v| v.as_float().or_else(|| v.as_integer().map(|i| i as f64)))
            .unwrap_or(1.3);
        return (spacing, spacing * h_factor);
    }
    (0.05, 0.065)
}

struct SampleRow {
    t: f64,
    p: [f64; 8],
    h: [f64; 4],
    max_speed: f64,
    rho_min: f64,
    rho_max: f64,
    total_mass: f64,
}

struct SphericRecorder {
    case_name: String,
    output_csv: Option<String>,
    spacing: f64,
    h_probe: f64,
    sample_dt: f64,
    progress_dt: f64,
    next_sample_t: f64,
    next_progress_t: f64,
    step: u64,
    start_instant: Instant,
    max_wall_secs: f64,
    n_fluid_initial: usize,
    mass_initial: f64,
    rows: Vec<SampleRow>,
}

impl Default for SphericRecorder {
    fn default() -> Self {
        Self {
            case_name: "spheric_test2".to_string(),
            output_csv: None,
            spacing: 0.05,
            h_probe: 0.065,
            sample_dt: 0.005,
            progress_dt: 0.5,
            next_sample_t: 0.0,
            next_progress_t: 0.5,
            step: 0,
            start_instant: Instant::now(),
            max_wall_secs: 3600.0,
            n_fluid_initial: 0,
            mass_initial: 0.0,
            rows: Vec::new(),
        }
    }
}

/// Evaluate all 4 wave gauges and 8 pressure sensors with MPI reductions.
fn measure_sensors(
    atoms: &Atom,
    sph: &SphAtom,
    comm: &CommResource,
    g: [f64; 3],
    spacing: f64,
    h_probe: f64,
    t: f64,
) -> SampleRow {
    let n = atoms.nlocal() as usize;
    // Square gauge column half-width = 1.5 * spacing -> area = (3 * spacing)^2.
    // Volume-integrated water height H_k = sum(V_0) / A_col using the conserved
    // reference particle volume V_0 = spacing^3 (avoiding 1/rho inflation on
    // rarefied free-surface splash droplets), matching resistance-wire gauges.
    let half_w = 1.5 * spacing;
    let col_area = (2.0 * half_w) * (2.0 * half_w);
    let vol0 = spacing * spacing * spacing;
    let r_cut = 2.0 * h_probe;
    let r_cut2 = r_cut * r_cut;

    let mut h_vol = [0.0f64; 4];
    let mut p_num = [0.0f64; 8];
    let mut p_den = [0.0f64; 8];
    let mut max_speed = 0.0f64;
    let mut rho_min = 1.0e30_f64;
    let mut rho_max = -1.0e30_f64;
    let mut total_mass = 0.0f64;

    for i in 0..n {
        if sph.is_boundary[i] > 0.5 {
            continue;
        }
        let pos = atoms.pos[i];
        let vel = atoms.vel[i];
        let rho = sph.density[i];
        let mass = sph.particle_mass[i];
        let press = sph.pressure[i];

        total_mass += mass;
        let speed = (vel[0] * vel[0] + vel[1] * vel[1] + vel[2] * vel[2]).sqrt();
        if speed > max_speed {
            max_speed = speed;
        }
        if rho < rho_min {
            rho_min = rho;
        }
        if rho > rho_max {
            rho_max = rho;
        }

        // Wave gauges H1..H4
        for (k, gauge) in H_GAUGES.iter().enumerate() {
            if (pos[0] - gauge[0]).abs() <= half_w && (pos[1] - gauge[1]).abs() <= half_w {
                h_vol[k] += vol0;
            }
        }

        // Pressure sensors P1..P8 (Shepard-normalized Wendland C2 + Adami hydrostatic term)
        if pos[0] > 0.6635 - r_cut
            && pos[0] < 0.8245 + r_cut
            && pos[1] > 0.4745 - r_cut
            && pos[1] < 0.4745 + r_cut
            && pos[2] < 0.161 + r_cut
        {
            for (m, sensor) in P_SENSORS.iter().enumerate() {
                let rx = sensor[0] - pos[0];
                let ry = sensor[1] - pos[1];
                let rz = sensor[2] - pos[2];
                let r2 = rx * rx + ry * ry + rz * rz;
                if r2 < r_cut2 {
                    let r = r2.sqrt();
                    let w = KERNEL.w(r, h_probe);
                    let p_ext = press + rho * (g[0] * rx + g[1] * ry + g[2] * rz);
                    p_num[m] += p_ext * w;
                    p_den[m] += w;
                }
            }
        }
    }

    if comm.size() > 1 {
        for v in &mut h_vol {
            *v = comm.all_reduce_sum_f64(*v);
        }
        for v in &mut p_num {
            *v = comm.all_reduce_sum_f64(*v);
        }
        for v in &mut p_den {
            *v = comm.all_reduce_sum_f64(*v);
        }
        total_mass = comm.all_reduce_sum_f64(total_mass);
        max_speed = -comm.all_reduce_min_f64(-max_speed);
        rho_min = comm.all_reduce_min_f64(rho_min);
        rho_max = -comm.all_reduce_min_f64(-rho_max);
    }

    let mut h_out = [0.0f64; 4];
    for k in 0..4 {
        h_out[k] = h_vol[k] / col_area;
    }
    let mut p_out = [0.0f64; 8];
    for m in 0..8 {
        if p_den[m] > 1.0e-12 {
            p_out[m] = (p_num[m] / p_den[m]).max(0.0);
        }
    }

    SampleRow {
        t,
        p: p_out,
        h: h_out,
        max_speed,
        rho_min,
        rho_max,
        total_mass,
    }
}

fn setup_recorder(
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    config: Res<Config>,
    comm: Res<CommResource>,
    gravity: Res<SphGravity>,
    mut rec: ResMut<SphericRecorder>,
) {
    let sph = registry.expect::<SphAtom>("setup_recorder");
    let (spacing, h_probe) = fluid_spacing_and_h(&config);
    rec.case_name = cfg_str(&config, "bench", "case").unwrap_or_else(|| "spheric_test2".into());
    rec.output_csv = cfg_str(&config, "bench", "output_csv");
    rec.spacing = spacing;
    rec.h_probe = h_probe;
    rec.sample_dt = cfg_f64(&config, "bench", "sample_dt", 0.005);
    rec.progress_dt = cfg_f64(&config, "bench", "progress_dt", 0.5);
    rec.max_wall_secs = cfg_f64(&config, "bench", "max_wall_secs", 3600.0);
    rec.start_instant = Instant::now();
    rec.next_sample_t = rec.sample_dt;
    rec.next_progress_t = rec.progress_dt;

    let n = atoms.nlocal() as usize;
    let mut n_fluid = 0usize;
    let mut n_bnd = 0usize;
    for &flag in &sph.is_boundary[..n] {
        if flag > 0.5 {
            n_bnd += 1;
        } else {
            n_fluid += 1;
        }
    }
    if comm.size() > 1 {
        n_fluid = comm.all_reduce_sum_f64(n_fluid as f64).round() as usize;
        n_bnd = comm.all_reduce_sum_f64(n_bnd as f64).round() as usize;
    }
    rec.n_fluid_initial = n_fluid;

    let row0 = measure_sensors(&atoms, &sph, &comm, gravity.g, spacing, h_probe, 0.0);
    rec.mass_initial = row0.total_mass;

    if comm.rank() == 0 {
        println!(
            "bench_spheric_test2 [{}]: ranks={} n_fluid={} n_boundary={} dx={:.4}m h={:.4}m dt={:.3e}s",
            rec.case_name,
            comm.size(),
            n_fluid,
            n_bnd,
            spacing,
            h_probe,
            atoms.dt
        );
        println!(
            "  t=0.000s H=[{:.3},{:.3},{:.3},{:.3}]m rho=[{:.1},{:.1}] mass={:.2}kg",
            row0.h[0], row0.h[1], row0.h[2], row0.h[3], row0.rho_min, row0.rho_max, row0.total_mass
        );
    }
    rec.rows.push(row0);
}

fn record_step(
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    comm: Res<CommResource>,
    gravity: Res<SphGravity>,
    mut rec: ResMut<SphericRecorder>,
) {
    rec.step += 1;
    let t = rec.step as f64 * atoms.dt;

    if t + 1.0e-12 >= rec.next_sample_t {
        let sph = registry.expect::<SphAtom>("record_step");
        let row = measure_sensors(
            &atoms,
            &sph,
            &comm,
            gravity.g,
            rec.spacing,
            rec.h_probe,
            t,
        );
        if t + 1.0e-12 >= rec.next_progress_t {
            if comm.rank() == 0 {
                let wall = rec.start_instant.elapsed().as_secs_f64();
                let sps = rec.step as f64 / wall.max(1.0e-6);
                println!(
                    "  t={:.3}s (step {}, {:.1}s wall, {:.1} steps/s): H=[{:.3},{:.3},{:.3},{:.3}]m P1={:.0}Pa P3={:.0}Pa vmax={:.2}m/s rho=[{:.1},{:.1}]",
                    row.t,
                    rec.step,
                    wall,
                    sps,
                    row.h[0],
                    row.h[1],
                    row.h[2],
                    row.h[3],
                    row.p[0],
                    row.p[2],
                    row.max_speed,
                    row.rho_min,
                    row.rho_max,
                );
            }
            while rec.next_progress_t <= t + 1.0e-12 {
                rec.next_progress_t += rec.progress_dt;
            }
        }
        rec.rows.push(row);
        while rec.next_sample_t <= t + 1.0e-12 {
            rec.next_sample_t += rec.sample_dt;
        }
        // Synchronized wall-clock cap check on sample cadence so a slow run
        // flushes partial data and exits cleanly instead of hanging.
        let wall_local = rec.start_instant.elapsed().as_secs_f64();
        let wall_max = if comm.size() > 1 {
            -comm.all_reduce_min_f64(-wall_local)
        } else {
            wall_local
        };
        if wall_max >= rec.max_wall_secs {
            if comm.rank() == 0 {
                eprintln!(
                    "WALL_CAP: {} reached {:.1}s >= {:.1}s at t={:.3}s (step {}); flushing partial CSV",
                    rec.case_name, wall_max, rec.max_wall_secs, t, rec.step
                );
                if let Some(ref csv_path) = rec.output_csv {
                    let _ = write_csv(csv_path, &rec.rows);
                }
            }
            std::process::exit(2);
        }
    }
}

fn write_csv(path: &str, rows: &[SampleRow]) -> std::io::Result<()> {
    let p = Path::new(path);
    if let Some(parent) = p.parent() {
        fs::create_dir_all(parent)?;
    }
    let f = File::create(p)?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "t_s,P1_Pa,P2_Pa,P3_Pa,P4_Pa,P5_Pa,P6_Pa,P7_Pa,P8_Pa,H1_m,H2_m,H3_m,H4_m,max_speed_ms,rho_min,rho_max,total_mass_kg"
    )?;
    for r in rows {
        writeln!(
            w,
            "{:.6},{:.2},{:.2},{:.2},{:.2},{:.2},{:.2},{:.2},{:.2},{:.5},{:.5},{:.5},{:.5},{:.4},{:.2},{:.2},{:.4}",
            r.t,
            r.p[0], r.p[1], r.p[2], r.p[3], r.p[4], r.p[5], r.p[6], r.p[7],
            r.h[0], r.h[1], r.h[2], r.h[3],
            r.max_speed, r.rho_min, r.rho_max, r.total_mass
        )?;
    }
    w.flush()
}

fn main() {
    let mut app = App::new();
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);

    app.add_resource(SphericRecorder::default());
    app.add_setup_system(setup_recorder, ScheduleSetupSet::PostSetup);
    app.add_update_system(record_step, ParticleSimScheduleSet::PostFinalIntegration);

    app.add_cleanup_with_app(move |app| {
        let atoms = app.get_resource_ref::<Atom>().expect("Atom");
        let comm = app.get_resource_ref::<CommResource>().expect("CommResource");
        let rec = app
            .get_resource_ref::<SphericRecorder>()
            .expect("SphericRecorder");

        if comm.rank() != 0 {
            return;
        }

        let wall = rec.start_instant.elapsed().as_secs_f64();
        let t_final = rec.step as f64 * atoms.dt;
        let last = rec.rows.last();
        let mass_drift = last
            .map(|r| (r.total_mass - rec.mass_initial).abs() / rec.mass_initial.max(1.0e-12))
            .unwrap_or(0.0);

        let mut p1_peak = 0.0f64;
        let mut p1_t = 0.0f64;
        let mut p3_peak = 0.0f64;
        let mut p3_t = 0.0f64;
        let mut h2_max = 0.0f64;
        let mut h4_min = 1.0e30_f64;
        let mut finite_ok = true;
        for r in &rec.rows {
            if !r.max_speed.is_finite() || !r.rho_max.is_finite() {
                finite_ok = false;
            }
            if r.t < 1.5 {
                if r.p[0] > p1_peak {
                    p1_peak = r.p[0];
                    p1_t = r.t;
                }
                if r.p[2] > p3_peak {
                    p3_peak = r.p[2];
                    p3_t = r.t;
                }
            }
            if r.h[1] > h2_max {
                h2_max = r.h[1];
            }
            if r.h[3] < h4_min {
                h4_min = r.h[3];
            }
        }

        if let Some(ref csv_path) = rec.output_csv {
            if let Err(e) = write_csv(csv_path, &rec.rows) {
                eprintln!("ERROR writing {}: {}", csv_path, e);
                std::process::exit(1);
            }
            println!("Wrote {} samples to {}", rec.rows.len(), csv_path);
        }

        println!("SUMMARY case={}", rec.case_name);
        println!("SUMMARY ranks={}", comm.size());
        println!("SUMMARY n_fluid={}", rec.n_fluid_initial);
        println!("SUMMARY steps={}", rec.step);
        println!("SUMMARY t_final_s={:.4}", t_final);
        println!("SUMMARY wall_s={:.2}", wall);
        println!("SUMMARY mass_rel_drift={:.3e}", mass_drift);
        println!("SUMMARY p1_peak_Pa={:.1} p1_peak_t_s={:.3}", p1_peak, p1_t);
        println!("SUMMARY p3_peak_Pa={:.1} p3_peak_t_s={:.3}", p3_peak, p3_t);
        println!("SUMMARY h2_max_m={:.4} h4_min_m={:.4}", h2_max, h4_min);
        println!("SUMMARY finite_ok={}", finite_ok);

        if !finite_ok {
            eprintln!("FAIL: non-finite values detected in {}", rec.case_name);
            std::process::exit(1);
        }
    });

    app.start();
}
