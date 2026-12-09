//! MPI invariance driver for the `soil_sph_core::free_surface` plugin.
//!
//! Runs a small granular slump with [`FreeSurfaceProfilePlugin`] attached and
//! writes every recorded quantity at full `f64` precision to `<output>/raw.txt`
//! (history rows, snapshot profiles, final profile) together with the plugin's
//! own CSVs. `mpi_invariance.py` runs it on 1, 2 and 4 ranks and compares.
//!
//! Run:
//!   cargo run --release --example free_surface_profile -- \
//!       examples/free_surface_profile/config.toml

use soil_sph_core::prelude::*;
use std::fmt::Write as _;

const SPACING: f64 = 0.005;
const DX_BIN: f64 = 0.005;
const SPAN: f64 = 0.145; // domain half-width minus one bin
const T_REF: f64 = 0.05;

fn probe_config(_config: &Config) -> FreeSurfaceProfileConfig {
    FreeSurfaceProfileConfig {
        grid: ProfileGrid::new(SPAN, DX_BIN, (2.0 * SPAN / DX_BIN).round() as usize),
        surface_offset: 0.5 * SPACING,
        toe_threshold: 0.5 * SPACING,
        time_ref: T_REF,
        sample_interval_steps: 200,
        initial_snapshot: Some("t0".to_string()),
        snapshots: vec![
            SnapshotRequest {
                label: "half".to_string(),
                at: 0.5,
                time_scale: T_REF,
            },
            SnapshotRequest {
                label: "one".to_string(),
                at: 1.0,
                time_scale: T_REF,
            },
            SnapshotRequest {
                label: "abs80ms".to_string(),
                at: 0.08,
                time_scale: 1.0,
            },
        ],
        history_capacity: 4000 / 200 + 2,
    }
}

fn main() {
    let mut app = App::new();
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin)
        .add_plugins(FreeSurfaceProfilePlugin::new(probe_config));

    let out = std::rc::Rc::new(std::cell::RefCell::new(
        None::<(bool, Option<String>, String)>,
    ));
    let slot = std::rc::Rc::clone(&out);
    app.add_cleanup_with_app(move |app| {
        let atoms = app.get_resource_ref::<Atom>().expect("Atom");
        let registry = app
            .get_resource_ref::<AtomDataRegistry>()
            .expect("registry");
        let sph = registry.expect::<SphAtom>("free_surface_profile cleanup");
        let comm = app
            .get_resource_ref::<CommResource>()
            .expect("CommResource");
        let rec = app
            .get_resource_ref::<FreeSurfaceProfiler>()
            .expect("profiler");
        let cfg = rec.config().expect("configured");
        let mut prof = vec![0.0; cfg.grid.nbins];
        let fin = FreeSurfaceProfiler::measure_into(cfg, &atoms, &sph, &comm, &mut prof);

        let mut raw = String::new();
        let h = rec.history();
        for k in 0..h.len() {
            let _ = writeln!(
                raw,
                "HIST {k} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e}",
                h.t[k],
                h.x_front[k],
                h.front_reach[k],
                h.h_center[k],
                h.h_max[k],
                h.max_speed[k],
                h.kinetic_energy[k]
            );
        }
        let snaps = rec.snapshots();
        for k in 0..snaps.len() {
            let _ = write!(raw, "SNAP {} {:.17e}", snaps.label[k], snaps.t[k]);
            for v in snaps.profile(k) {
                let _ = write!(raw, " {v:.17e}");
            }
            raw.push('\n');
        }
        let _ = write!(
            raw,
            "FINAL {} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e}",
            fin.sample.n_mobile,
            fin.x_front,
            fin.sample.front_reach,
            fin.h_max,
            fin.sample.max_speed,
            fin.sample.max_temperature,
            fin.sample.kinetic_energy
        );
        for v in &prof {
            let _ = write!(raw, " {v:.17e}");
        }
        raw.push('\n');
        let toe = contiguous_toe(&prof, cfg.grid.span, cfg.grid.dx, cfg.toe_threshold);
        let an = normalized_profile_area(&prof, cfg.grid.span, cfg.grid.dx, toe, fin.h_max);
        let t_arr = arrest_time(&h.t, &h.front_reach, 0.025, fin.sample.front_reach, 0.95);
        let _ = writeln!(raw, "DERIVED {toe:.17e} {an:.17e} {t_arr:.17e}");

        let is_root = comm.rank() == 0;
        if is_root {
            println!(
                "free_surface_profile: ranks={} n_mobile={} history={} snapshots={} \
                 toe={toe:.5} A_n={an:.4} t95={t_arr:.4}",
                comm.size(),
                fin.sample.n_mobile,
                h.len(),
                snaps.len()
            );
        }
        let dir = app
            .get_resource_ref::<Input>()
            .and_then(|i| i.output_dir.clone());
        if is_root {
            if let Some(d) = &dir {
                let _ = std::fs::create_dir_all(d);
                let _ = std::fs::write(format!("{d}/front_history.csv"), rec.history_csv(0.025));
                let _ = std::fs::write(
                    format!("{d}/transient_profiles.csv"),
                    rec.snapshots_csv(None),
                );
                let _ = std::fs::write(format!("{d}/profile.csv"), profile_csv(&cfg.grid, &prof));
            }
        }
        *slot.borrow_mut() = Some((is_root, dir, raw));
    });
    app.start();

    let (is_root, dir, raw) = out.borrow_mut().take().expect("cleanup ran");
    if is_root {
        if let Some(d) = dir {
            std::fs::write(format!("{d}/raw.txt"), raw).expect("write raw.txt");
        }
    }
}
