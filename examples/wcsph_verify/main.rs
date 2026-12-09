//! Newtonian WCSPH (Tait EOS + Marrone δ-SPH + Morris viscosity) verification
//! driver for analytical hydrostatic, Couette, Poiseuille, and 2-D dam-break
//! cases with MPI reductions for 1/2/4-rank invariance testing.
//!
//! Run:
//!   cargo run --release --features mpi_backend --example wcsph_verify -- <config.toml>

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

struct ReducedMetrics {
    is_root: bool,
    case_name: String,
    n_fluid: usize,
    total_mass: f64,
    rel_l2: f64,
    v_max: f64,
    max_speed: f64,
    max_transverse: f64,
    x_front: f64,
    x_min: f64,
    z_max: f64,
    z_min: f64,
    rho_min: f64,
    rho_max: f64,
    sum_p: f64,
    sum_ke: f64,
    l0: f64,
    h0: f64,
    u_ref: f64,
    v_max_exact: f64,
}

fn main() {
    let mut app = App::new();
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);

    let reduced = std::rc::Rc::new(std::cell::RefCell::new(None::<ReducedMetrics>));
    let reduced_slot = std::rc::Rc::clone(&reduced);

    app.add_cleanup_with_app(move |app| {
        let atoms = app.get_resource_ref::<Atom>().expect("Atom");
        let reg = app
            .get_resource_ref::<AtomDataRegistry>()
            .expect("AtomDataRegistry");
        let sph = reg.expect::<SphAtom>("wcsph_verify cleanup");
        let config = app.get_resource_ref::<Config>().expect("Config");
        let comm = app.get_resource_ref::<CommResource>().expect("CommResource");

        let case_name =
            cfg_str(&config, "verify", "case").unwrap_or_else(|| "hydrostatic".to_string());
        let h0 = cfg_f64(&config, "verify", "h0", 0.10);
        let l0 = cfg_f64(&config, "verify", "l0", 0.10);
        let u_ref = cfg_f64(&config, "verify", "u_ref", 0.01);
        let nu = cfg_f64(&config, "verify", "nu", 1.0e-4);
        let fx = cfg_f64(&config, "verify", "fx", 0.08);
        let rho0 = cfg_f64(&config, "verify", "rho0", 1000.0);
        let g = cfg_f64(&config, "verify", "g", 9.81);
        let v_max_exact = fx * h0 * h0 / (8.0 * nu);

        let n = atoms.nlocal() as usize;
        let mut n_fluid = 0usize;
        let mut total_mass = 0.0f64;
        let mut l2_err2 = 0.0f64;
        let mut l2_ref2 = 0.0f64;
        let mut v_max = 0.0f64;
        let mut max_speed = 0.0f64;
        let mut max_transverse = 0.0f64;
        let mut x_front = -1.0e30_f64;
        let mut x_min = 1.0e30_f64;
        let mut z_max = -1.0e30_f64;
        let mut z_min = 1.0e30_f64;
        let mut rho_min = 1.0e30_f64;
        let mut rho_max = -1.0e30_f64;
        let mut sum_p = 0.0f64;
        let mut sum_ke = 0.0f64;

        for i in 0..n {
            if sph.is_boundary[i] > 0.5 {
                continue;
            }
            n_fluid += 1;
            let m = sph.particle_mass[i];
            let p = atoms.pos[i];
            let v = atoms.vel[i];
            let speed2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
            total_mass += m;
            sum_p += sph.pressure[i];
            sum_ke += 0.5 * m * speed2;
            v_max = v_max.max(v[0]);
            max_speed = max_speed.max(speed2.sqrt());
            max_transverse = max_transverse.max(v[1].abs()).max(v[2].abs());
            x_front = x_front.max(p[0]);
            x_min = x_min.min(p[0]);
            z_max = z_max.max(p[2]);
            z_min = z_min.min(p[2]);
            rho_min = rho_min.min(sph.density[i]);
            rho_max = rho_max.max(sph.density[i]);

            match case_name.as_str() {
                "hydrostatic" => {
                    if p[2] < h0 - 0.015 {
                        let p_exact = rho0 * g * (h0 - p[2]);
                        let err = sph.pressure[i] - p_exact;
                        l2_err2 += err * err;
                        l2_ref2 += p_exact * p_exact;
                    }
                }
                "couette" => {
                    let v_exact = u_ref * (p[2] / h0);
                    let err = v[0] - v_exact;
                    l2_err2 += err * err;
                    l2_ref2 += v_exact * v_exact;
                }
                "poiseuille" => {
                    let v_exact = (fx / (2.0 * nu)) * p[2] * (h0 - p[2]);
                    let err = v[0] - v_exact;
                    l2_err2 += err * err;
                    l2_ref2 += v_exact * v_exact;
                }
                _ => {}
            }
        }

        let is_root = comm.rank() == 0;
        if comm.size() > 1 {
            n_fluid = comm.all_reduce_sum_f64(n_fluid as f64).round() as usize;
            total_mass = comm.all_reduce_sum_f64(total_mass);
            l2_err2 = comm.all_reduce_sum_f64(l2_err2);
            l2_ref2 = comm.all_reduce_sum_f64(l2_ref2);
            sum_p = comm.all_reduce_sum_f64(sum_p);
            sum_ke = comm.all_reduce_sum_f64(sum_ke);
            v_max = -comm.all_reduce_min_f64(-v_max);
            max_speed = -comm.all_reduce_min_f64(-max_speed);
            max_transverse = -comm.all_reduce_min_f64(-max_transverse);
            x_front = -comm.all_reduce_min_f64(-x_front);
            x_min = comm.all_reduce_min_f64(x_min);
            z_max = -comm.all_reduce_min_f64(-z_max);
            z_min = comm.all_reduce_min_f64(z_min);
            rho_min = comm.all_reduce_min_f64(rho_min);
            rho_max = -comm.all_reduce_min_f64(-rho_max);
        }

        let rel_l2 = if l2_ref2 > 0.0 {
            (l2_err2 / l2_ref2).sqrt()
        } else {
            0.0
        };

        *reduced_slot.borrow_mut() = Some(ReducedMetrics {
            is_root,
            case_name,
            n_fluid,
            total_mass,
            rel_l2,
            v_max,
            max_speed,
            max_transverse,
            x_front,
            x_min,
            z_max,
            z_min,
            rho_min,
            rho_max,
            sum_p,
            sum_ke,
            l0,
            h0,
            u_ref,
            v_max_exact,
        });
    });

    app.start();

    let m = reduced
        .borrow_mut()
        .take()
        .expect("cleanup callback must run during app.start()");
    if !m.is_root {
        return;
    }

    println!("METRIC case={}", m.case_name);
    println!("METRIC n_fluid={}", m.n_fluid);
    println!("METRIC total_mass={:.12e}", m.total_mass);
    println!("METRIC rel_l2={:.12e}", m.rel_l2);
    println!("METRIC v_max={:.12e}", m.v_max);
    println!("METRIC max_speed={:.12e}", m.max_speed);
    println!("METRIC max_transverse={:.12e}", m.max_transverse);
    println!("METRIC x_front={:.12e}", m.x_front);
    println!("METRIC x_min={:.12e}", m.x_min);
    println!("METRIC z_max={:.12e}", m.z_max);
    println!("METRIC z_min={:.12e}", m.z_min);
    println!("METRIC rho_min={:.12e}", m.rho_min);
    println!("METRIC rho_max={:.12e}", m.rho_max);
    println!("METRIC sum_p={:.12e}", m.sum_p);
    println!("METRIC sum_ke={:.12e}", m.sum_ke);

    let pass = match m.case_name.as_str() {
        "hydrostatic" => {
            m.rel_l2 < 0.03
                && (m.rho_max - 1000.0).abs() / 1000.0 < 0.01
                && (m.rho_min - 1000.0).abs() / 1000.0 < 0.01
                && m.max_speed < 0.05
        }
        "couette" => m.rel_l2 < 0.02 && m.max_transverse < 5.0e-3 * m.u_ref,
        "poiseuille" => {
            m.rel_l2 < 0.05 && (m.v_max - m.v_max_exact).abs() / m.v_max_exact < 0.04
        }
        "dambreak" => {
            let x_star = m.x_front / m.l0;
            let h_star = m.z_max / m.h0;
            (1.7..=3.3).contains(&x_star)
                && h_star < 0.96
                && m.z_min > -0.006
                && m.x_min > -0.006
                && (m.rho_max - 1000.0) / 1000.0 < 0.02
                && m.rho_min > 850.0
        }
        other => panic!("unknown verify case: {other}"),
    };

    if !pass {
        eprintln!("FAIL: wcsph_verify case '{}' did not meet pass band", m.case_name);
        std::process::exit(1);
    }
    println!("PASS: wcsph_verify case '{}'", m.case_name);
}
