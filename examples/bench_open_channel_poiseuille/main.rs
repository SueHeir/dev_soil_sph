//! Open-channel laminar Poiseuille flow with Tafuni et al. (2018) open
//! Inlet/Outlet buffer zones (zero body force; pressure-driven by viscous
//! drag against prescribed parabolic inlet velocity and constant outlet
//! pressure).
//!
//! Run:
//!   cargo run --release --example bench_open_channel_poiseuille -- examples/bench_open_channel_poiseuille/config.toml
//!   mpirun -np 4 target/release/examples/bench_open_channel_poiseuille examples/bench_open_channel_poiseuille/config.toml

use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;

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

struct PoiseuilleMetrics {
    is_root: bool,
    n_fluid: usize,
    total_spawned: u64,
    total_removed: u64,
    vel_rel_l2: f64,
    v_max_meas: f64,
    v_max_exact: f64,
    dp_dx_meas: f64,
    dp_dx_exact: f64,
    dp_dx_rel_err: f64,
    max_transverse: f64,
    rho_min: f64,
    rho_max: f64,
    sum_ke: f64,
    expect_reject: bool,
}

fn main() {
    let mut app = App::new();
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphOpenBoundaryPlugin);

    let reduced = std::rc::Rc::new(std::cell::RefCell::new(None::<PoiseuilleMetrics>));
    let reduced_slot = std::rc::Rc::clone(&reduced);

    app.add_cleanup_with_app(move |app| {
        let atoms = app.get_resource_ref::<Atom>().expect("Atom");
        let reg = app
            .get_resource_ref::<AtomDataRegistry>()
            .expect("AtomDataRegistry");
        let sph = reg.expect::<SphAtom>("poiseuille cleanup");
        let config = app.get_resource_ref::<Config>().expect("Config");
        let comm = app.get_resource_ref::<CommResource>().expect("CommResource");
        let ob = app
            .get_resource_ref::<SphOpenBoundaries>()
            .expect("SphOpenBoundaries");

        let h_chan = cfg_f64(&config, "validation", "h_chan", 0.01);
        let l_chan = cfg_f64(&config, "validation", "l_chan", 0.04);
        let u_max = cfg_f64(&config, "validation", "u_max", 0.015);
        let mu_ref = cfg_f64(&config, "validation", "mu_ref", 0.1);
        let p_out = cfg_f64(&config, "validation", "p_out", 50.0);
        let x_meas_lo = cfg_f64(&config, "validation", "x_meas_lo", 0.008);
        let x_meas_hi = cfg_f64(&config, "validation", "x_meas_hi", 0.032);
        let nz_bins = cfg_usize(&config, "validation", "nz_bins", 10);
        let nx_bins = cfg_usize(&config, "validation", "nx_bins", 16);
        let expect_reject = cfg_str(&config, "validation", "expect")
            .map(|s| s == "reject")
            .unwrap_or(false);
        let out_dir = cfg_str(&config, "validation", "out_dir");

        let dp_dx_exact = -8.0 * mu_ref * u_max / (h_chan * h_chan);

        let n = atoms.nlocal() as usize;
        let mut n_fluid = 0usize;
        let mut l2_err2 = 0.0f64;
        let mut l2_ref2 = 0.0f64;
        let mut v_max_meas = 0.0f64;
        let mut max_transverse = 0.0f64;
        let mut rho_min = 1.0e30_f64;
        let mut rho_max = -1.0e30_f64;
        let mut sum_ke = 0.0f64;

        // Linear regression accumulators for dp/dx over [x_meas_lo, x_meas_hi].
        let mut n_mid = 0usize;
        let mut sum_x = 0.0f64;
        let mut sum_p = 0.0f64;
        let mut sum_xx = 0.0f64;
        let mut sum_xp = 0.0f64;

        // Binned profiles for CSV output (reduced across MPI ranks).
        let mut z_vx_sum = vec![0.0f64; nz_bins];
        let mut z_cnt = vec![0.0f64; nz_bins];
        let mut x_p_sum = vec![0.0f64; nx_bins];
        let mut x_cnt = vec![0.0f64; nx_bins];

        for i in 0..n {
            if sph.is_boundary[i] > 0.5 || is_open_boundary(sph.open_boundary_id[i]) {
                continue;
            }
            n_fluid += 1;
            let p = atoms.pos[i];
            let v = atoms.vel[i];
            let m = sph.particle_mass[i];
            let speed2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
            sum_ke += 0.5 * m * speed2;
            rho_min = rho_min.min(sph.density[i]);
            rho_max = rho_max.max(sph.density[i]);

            // Axial pressure bin across [0, l_chan].
            if p[0] >= 0.0 && p[0] < l_chan {
                let bx = ((p[0] / l_chan) * nx_bins as f64).floor() as isize;
                if bx >= 0 && (bx as usize) < nx_bins {
                    x_p_sum[bx as usize] += sph.pressure[i];
                    x_cnt[bx as usize] += 1.0;
                }
            }

            if p[0] >= x_meas_lo && p[0] <= x_meas_hi {
                let eta = (p[2] / h_chan).clamp(0.0, 1.0);
                let v_exact = 4.0 * u_max * eta * (1.0 - eta);
                let err = v[0] - v_exact;
                l2_err2 += err * err;
                l2_ref2 += v_exact * v_exact;
                v_max_meas = v_max_meas.max(v[0]);
                max_transverse = max_transverse.max(v[1].abs()).max(v[2].abs());

                sum_x += p[0];
                sum_p += sph.pressure[i];
                sum_xx += p[0] * p[0];
                sum_xp += p[0] * sph.pressure[i];
                n_mid += 1;

                let bz = (eta * nz_bins as f64).floor() as isize;
                let bz = bz.clamp(0, (nz_bins - 1) as isize) as usize;
                z_vx_sum[bz] += v[0];
                z_cnt[bz] += 1.0;
            }
        }

        let is_root = comm.rank() == 0;
        if comm.size() > 1 {
            n_fluid = comm.all_reduce_sum_f64(n_fluid as f64).round() as usize;
            n_mid = comm.all_reduce_sum_f64(n_mid as f64).round() as usize;
            l2_err2 = comm.all_reduce_sum_f64(l2_err2);
            l2_ref2 = comm.all_reduce_sum_f64(l2_ref2);
            sum_x = comm.all_reduce_sum_f64(sum_x);
            sum_p = comm.all_reduce_sum_f64(sum_p);
            sum_xx = comm.all_reduce_sum_f64(sum_xx);
            sum_xp = comm.all_reduce_sum_f64(sum_xp);
            sum_ke = comm.all_reduce_sum_f64(sum_ke);
            v_max_meas = -comm.all_reduce_min_f64(-v_max_meas);
            max_transverse = -comm.all_reduce_min_f64(-max_transverse);
            rho_min = comm.all_reduce_min_f64(rho_min);
            rho_max = -comm.all_reduce_min_f64(-rho_max);
            for k in 0..nz_bins {
                z_vx_sum[k] = comm.all_reduce_sum_f64(z_vx_sum[k]);
                z_cnt[k] = comm.all_reduce_sum_f64(z_cnt[k]);
            }
            for k in 0..nx_bins {
                x_p_sum[k] = comm.all_reduce_sum_f64(x_p_sum[k]);
                x_cnt[k] = comm.all_reduce_sum_f64(x_cnt[k]);
            }
        }

        let vel_rel_l2 = if l2_ref2 > 0.0 {
            (l2_err2 / l2_ref2).sqrt()
        } else {
            f64::NAN
        };
        let n_f = n_mid as f64;
        let denom = n_f * sum_xx - sum_x * sum_x;
        let dp_dx_meas = if denom.abs() > 1e-30 {
            (n_f * sum_xp - sum_x * sum_p) / denom
        } else {
            f64::NAN
        };
        let dp_dx_rel_err = (dp_dx_meas - dp_dx_exact).abs() / dp_dx_exact.abs();

        let total_spawned: u64 = ob.zones.iter().map(|z| z.total_spawned).sum();
        let total_removed: u64 = ob.zones.iter().map(|z| z.total_removed).sum();

        if is_root {
            if let Some(ref dir) = out_dir {
                let dir_path = PathBuf::from(dir);
                fs::create_dir_all(&dir_path).expect("create out_dir");

                let mut w_prof =
                    BufWriter::new(File::create(dir_path.join("profile.csv")).expect("profile.csv"));
                writeln!(w_prof, "z,vx_sph,vx_exact,count").unwrap();
                for k in 0..nz_bins {
                    let z_mid = (k as f64 + 0.5) / nz_bins as f64 * h_chan;
                    let eta = z_mid / h_chan;
                    let v_ex = 4.0 * u_max * eta * (1.0 - eta);
                    let v_m = if z_cnt[k] > 0.0 {
                        z_vx_sum[k] / z_cnt[k]
                    } else {
                        0.0
                    };
                    writeln!(w_prof, "{z_mid:.8e},{v_m:.8e},{v_ex:.8e},{}", z_cnt[k] as usize)
                        .unwrap();
                }

                let mut w_pres = BufWriter::new(
                    File::create(dir_path.join("pressure.csv")).expect("pressure.csv"),
                );
                writeln!(w_pres, "x,p_sph,p_exact,count").unwrap();
                for k in 0..nx_bins {
                    let x_mid = (k as f64 + 0.5) / nx_bins as f64 * l_chan;
                    let p_ex = p_out - dp_dx_exact * (l_chan - x_mid);
                    let p_m = if x_cnt[k] > 0.0 {
                        x_p_sum[k] / x_cnt[k]
                    } else {
                        0.0
                    };
                    writeln!(w_pres, "{x_mid:.8e},{p_m:.8e},{p_ex:.8e},{}", x_cnt[k] as usize)
                        .unwrap();
                }
            }
        }

        *reduced_slot.borrow_mut() = Some(PoiseuilleMetrics {
            is_root,
            n_fluid,
            total_spawned,
            total_removed,
            vel_rel_l2,
            v_max_meas,
            v_max_exact: u_max,
            dp_dx_meas,
            dp_dx_exact,
            dp_dx_rel_err,
            max_transverse,
            rho_min,
            rho_max,
            sum_ke,
            expect_reject,
        });
    });

    app.start();

    let m = reduced
        .borrow_mut()
        .take()
        .expect("cleanup callback must run");
    if !m.is_root {
        return;
    }

    println!("open_channel_poiseuille:");
    println!("  n_fluid:        {}", m.n_fluid);
    println!("  total_spawned:  {}", m.total_spawned);
    println!("  total_removed:  {}", m.total_removed);
    println!("  vel_rel_l2:     {:.6e}", m.vel_rel_l2);
    println!("  v_max_meas:     {:.6e}", m.v_max_meas);
    println!("  v_max_exact:    {:.6e}", m.v_max_exact);
    println!("  dp_dx_meas:     {:.6e}", m.dp_dx_meas);
    println!("  dp_dx_exact:    {:.6e}", m.dp_dx_exact);
    println!("  dp_dx_rel_err:  {:.6e}", m.dp_dx_rel_err);
    println!("  max_transverse: {:.6e}", m.max_transverse);
    println!("  rho_min:        {:.6e}", m.rho_min);
    println!("  rho_max:        {:.6e}", m.rho_max);
    println!("  sum_ke:         {:.6e}", m.sum_ke);

    let pass_band = m.total_spawned >= 30
        && m.total_removed >= 30
        && m.vel_rel_l2 < 0.05
        && m.dp_dx_rel_err < 0.10
        && m.max_transverse < 0.05 * m.v_max_exact;

    if m.expect_reject {
        if !pass_band {
            println!("VERDICT: PASS (negative control rejected as expected)");
        } else {
            println!("VERDICT: FAIL (negative control unexpectedly passed)");
            std::process::exit(1);
        }
    } else if pass_band {
        println!("VERDICT: PASS");
    } else {
        println!("VERDICT: FAIL");
        std::process::exit(1);
    }
}
