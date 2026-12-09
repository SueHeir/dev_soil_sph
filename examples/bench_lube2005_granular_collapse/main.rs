//! Track C paper benchmark: Lube, Huppert, Sparks & Freundt (2005),
//! "Collapses of two-dimensional granular columns", Phys. Rev. E 72, 041301
//! (DOI: 10.1103/PhysRevE.72.041301).
//!
//! Replicates 1:1 the Series A symmetric quasi-2D granular column collapse of
//! coarse quartz sand (`L_0 = d_i = 4.8 cm`, `rho_s = 2600 kg/m^3`,
//! `d = 1.5 mm`, angle of repose `theta_r = 31 deg -> mu_s = tan(31 deg) = 0.601`)
//! across aspect ratios `a = H_0 / L_0`, validating:
//!   1. Dimensionless runout `(L_inf - L_0) / L_0` (Eqs. 3-4, Figs. 9-10)
//!   2. Dimensionless final height `H_inf / L_0` (Eqs. 6-7, Fig. 11)
//!   3. Dimensionless collapse duration `t_inf / sqrt(L_0 / g)` (Eq. 17, Fig. 15)
//!   4. Final self-similar deposit area `A_n = int_0^1 (h/H_inf) d(x/L_inf)`
//!      for `a > 2.8` (Eq. 11, Fig. 12) and transient `h(x, t)` profiles &
//!      front kinematics `x_front(t)` (Figs. 3, 14, 16).
//!
//! Run:
//!   cargo run --release --example bench_lube2005_granular_collapse -- \
//!       examples/bench_lube2005_granular_collapse/config_a2.toml

use soil_sph_core::prelude::*;

const GRAVITY: f64 = 9.81;
const DEFAULT_L0: f64 = 0.048; // Series A coarse quartz sand (Table II, 4.8 cm)
const DEFAULT_SPACING: f64 = 0.004;
const SAMPLE_INTERVAL_STEPS: u64 = 250; // 0.005 s at dt = 2e-5 s (200 Hz, cf. 240 fps)
const SNAPSHOT_T_FRACS: &[f64] = &[0.15, 0.30, 0.50, 0.75, 1.00, 1.50];
const FREEFALL_CHECK_TIME_S: f64 = 0.083; // Lube 2005 Fig. 14 inset (83 ms)

fn value_f64(value: &toml::Value) -> Option<f64> {
    value
        .as_float()
        .or_else(|| value.as_integer().map(|i| i as f64))
}

fn table_f64(table: &toml::Table, key: &str) -> Option<f64> {
    table.get(key).and_then(value_f64)
}

fn array3(table: &toml::Table, key: &str) -> Option<[f64; 3]> {
    let arr = table.get(key)?.as_array()?;
    if arr.len() != 3 {
        return None;
    }
    Some([
        value_f64(&arr[0])?,
        value_f64(&arr[1])?,
        value_f64(&arr[2])?,
    ])
}

fn column_geometry(config: &Config) -> (f64, f64, f64) {
    let Some(inserts) = config
        .table
        .get("sph")
        .and_then(|v| v.as_table())
        .and_then(|sph| sph.get("insert"))
        .and_then(|v| v.as_array())
    else {
        return (DEFAULT_L0, 2.0 * DEFAULT_L0, DEFAULT_SPACING);
    };

    for insert in inserts {
        let Some(t) = insert.as_table() else { continue };
        if t.get("frozen").and_then(|v| v.as_bool()) == Some(true) {
            continue;
        }
        let Some(min) = array3(t, "region_min") else {
            continue;
        };
        let Some(max) = array3(t, "region_max") else {
            continue;
        };
        let l0 = min[0].abs().max(max[0].abs());
        let h0 = max[2] - min[2];
        let spacing = table_f64(t, "spacing").unwrap_or(DEFAULT_SPACING);
        if l0 > 0.0 && h0 > 0.0 {
            return (l0, h0, spacing);
        }
    }
    (DEFAULT_L0, 2.0 * DEFAULT_L0, DEFAULT_SPACING)
}

fn domain_span(config: &Config) -> f64 {
    config
        .table
        .get("domain")
        .and_then(|v| v.as_table())
        .map(|domain| {
            let x_low = table_f64(domain, "x_low").unwrap_or(-0.30);
            let x_high = table_f64(domain, "x_high").unwrap_or(0.30);
            x_low.abs().max(x_high.abs())
        })
        .unwrap_or(0.30)
}

fn expect_reject(config: &Config) -> bool {
    config
        .table
        .get("validation")
        .and_then(|v| v.as_table())
        .and_then(|t| t.get("expect"))
        .and_then(|e| e.as_str())
        == Some("reject")
}

/// Lube et al. (2005) Series A-B experimental runout band for `(L_inf - L_0)/L_0`.
/// - Low `a <= 1.8` (Eq. 3): Series A `1.2 a` (-15% = `1.02 a`) to Series B `1.6 a` (+15% = `1.84 a`).
/// - Transition `1.8 < a < 2.8`: linear blend between low-`a` and high-`a` envelopes.
/// - High `a >= 2.8` (Eq. 4): Series A `1.9 a^(2/3)` (-15% = `1.615 a^(2/3)`)
///   to Series B `2.2 a^(2/3)` (+15% = `2.53 a^(2/3)`).
fn lube_runout_band(a: f64) -> (f64, f64) {
    if a <= 1.8 {
        (0.85 * 1.2 * a, 1.15 * 1.6 * a)
    } else if a >= 2.8 {
        (0.85 * 1.9 * a.powf(2.0 / 3.0), 1.15 * 2.2 * a.powf(2.0 / 3.0))
    } else {
        let w = (a - 1.8) / (2.8 - 1.8);
        let lo = (1.0 - w) * (0.85 * 1.2 * a) + w * (0.85 * 1.9 * a.powf(2.0 / 3.0));
        let hi = (1.0 - w) * (1.15 * 1.6 * a) + w * (1.15 * 2.2 * a.powf(2.0 / 3.0));
        (lo, hi)
    }
}

/// Lube et al. (2005) Series A-B experimental height band for `H_inf / L_0`.
/// - Low `a <= 1.15` (Eq. 6): `a +/- 15%`.
/// - High `a > 1.15` (Eq. 7): Series B `1.0 a^(2/5)` (-15% = `0.85 a^(2/5)`)
///   to Series A `1.1 a^(2/5)` (+15% = `1.265 a^(2/5)`).
fn lube_height_band(a: f64) -> (f64, f64) {
    if a <= 1.15 {
        (0.85 * a, 1.15 * a)
    } else {
        (0.85 * 1.0 * a.powf(0.4), 1.15 * 1.1 * a.powf(0.4))
    }
}

/// Lube et al. (2005) Eq. (17) / Fig. 15 dimensionless collapse duration
/// `t_inf / sqrt(L_0 / g) = 3.3 a^(1/2)` with +/-25% experimental scatter band.
fn lube_duration_band(a: f64) -> (f64, f64) {
    let target = 3.3 * a.sqrt();
    (0.75 * target, 1.25 * target)
}

/// Lube et al. (2005) Eq. (11) normalized cross-sectional area `A_n = 0.37`
/// for self-similar deposits (`a > 2.8`), band `[0.30, 0.44]`.
const LUBE_AN_BAND: (f64, f64) = (0.30, 0.44);

/// Total number of steps over all `[[run]]` stages (sizes the history buffer).
fn total_run_steps(config: &Config) -> usize {
    config
        .table
        .get("run")
        .and_then(|v| v.as_array())
        .map(|runs| {
            runs.iter()
                .filter_map(|r| r.as_table())
                .filter_map(|t| t.get("steps").and_then(|v| v.as_integer()))
                .map(|s| s.max(0) as usize)
                .sum()
        })
        .unwrap_or(0)
}

/// Free-surface recorder setup for this benchmark: profile bins one particle
/// spacing wide over the domain minus one bin per side, free surface half a
/// spacing above particle centres, contiguous toe at `0.5 * spacing` (captures
/// resting monolayer particles whose top sits at `0.85-0.98 * spacing` under
/// weak compressibility; the 2-bin gap guard rejects ballistic stragglers),
/// history every `SAMPLE_INTERVAL_STEPS`, snapshots at `SNAPSHOT_T_FRACS` of
/// `t_ref = 3.3 sqrt(H0/g)` plus the Fig. 14 inset free-fall instant.
fn recorder_config(config: &Config) -> FreeSurfaceProfileConfig {
    let (_l0, h0, spacing) = column_geometry(config);
    let dx_bin = spacing;
    let span = domain_span(config) - dx_bin;
    let nbins = ((2.0 * span / dx_bin).round() as usize).max(2);
    let t_ref = 3.3 * (h0 / GRAVITY).sqrt();
    let mut snapshots: Vec<SnapshotRequest> = SNAPSHOT_T_FRACS
        .iter()
        .map(|&frac| SnapshotRequest {
            label: format!("T{:.2}", frac).replace('.', "p"),
            at: frac,
            time_scale: t_ref,
        })
        .collect();
    snapshots.push(SnapshotRequest {
        label: "t83ms".to_string(),
        at: FREEFALL_CHECK_TIME_S,
        time_scale: 1.0,
    });
    FreeSurfaceProfileConfig {
        grid: ProfileGrid::new(span, dx_bin, nbins),
        surface_offset: 0.5 * spacing,
        toe_threshold: 0.5 * spacing,
        time_ref: t_ref,
        sample_interval_steps: SAMPLE_INTERVAL_STEPS,
        initial_snapshot: Some("T0p00".to_string()),
        snapshots,
        history_capacity: total_run_steps(config) / SAMPLE_INTERVAL_STEPS as usize + 2,
    }
}

fn main() {
    let mut app = App::new();
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);

    app.add_plugins(FreeSurfaceProfilePlugin::new(recorder_config));

    struct FinalResult {
        is_root: bool,
        l0: f64,
        h0: f64,
        a: f64,
        spacing: f64,
        grid: ProfileGrid,
        t_final: f64,
        t_ref: f64,
        profile: Vec<f64>,
        front_reach: f64,
        max_speed: f64,
        max_t: f64,
        n_fluid: usize,
        output_dir: Option<String>,
        expect_reject: bool,
        history_t: Vec<f64>,
        history_reach: Vec<f64>,
        front_history_csv: String,
        transient_csv: String,
    }

    let final_slot = std::rc::Rc::new(std::cell::RefCell::new(None::<FinalResult>));
    let slot_clone = std::rc::Rc::clone(&final_slot);

    app.add_cleanup_with_app(move |app| {
        let atoms = app.get_resource_ref::<Atom>().expect("Atom");
        let registry = app
            .get_resource_ref::<AtomDataRegistry>()
            .expect("registry");
        let sph = registry.expect::<SphAtom>("lube final cleanup");
        let config = app.get_resource_ref::<Config>().expect("Config");
        let comm = app
            .get_resource_ref::<CommResource>()
            .expect("CommResource");
        let rec = app
            .get_resource_ref::<FreeSurfaceProfiler>()
            .expect("FreeSurfaceProfiler");
        let cfg = rec.config().expect("profiler configured at setup");
        let (l0, h0, spacing) = column_geometry(&config);

        let t_final = rec.step() as f64 * atoms.dt;
        let mut final_profile = vec![0.0f64; cfg.grid.nbins];
        let state = FreeSurfaceProfiler::measure_into(cfg, &atoms, &sph, &comm, &mut final_profile);
        let t_over_tref = t_final / cfg.time_ref;
        let is_root = comm.rank() == 0;
        let output_dir = app
            .get_resource_ref::<Input>()
            .and_then(|i| i.output_dir.clone());
        let write = is_root && output_dir.is_some();

        *slot_clone.borrow_mut() = Some(FinalResult {
            is_root,
            l0,
            h0,
            a: h0 / l0,
            spacing,
            grid: cfg.grid,
            t_final,
            t_ref: cfg.time_ref,
            front_reach: state.sample.front_reach,
            max_speed: state.sample.max_speed,
            max_t: state.sample.max_temperature,
            n_fluid: state.sample.n_mobile,
            output_dir,
            expect_reject: expect_reject(&config),
            history_t: rec.history().t.clone(),
            history_reach: rec.history().front_reach.clone(),
            front_history_csv: if write {
                rec.history_csv(l0)
            } else {
                String::new()
            },
            transient_csv: if write {
                rec.snapshots_csv(Some(("final", t_final, t_over_tref, &final_profile)))
            } else {
                String::new()
            },
            profile: final_profile,
        });
    });

    app.start();

    let res = final_slot
        .borrow_mut()
        .take()
        .expect("cleanup must populate FinalResult");

    let h_max = profile_max(&res.profile);
    let h_toe = 0.5 * res.spacing;
    let toe = contiguous_toe(&res.profile, res.grid.span, res.grid.dx, h_toe);

    let runout_n = (toe - res.l0) / res.l0;
    let hinf_n = h_max / res.l0;
    let t_inf_95 = arrest_time(
        &res.history_t,
        &res.history_reach,
        res.l0,
        res.front_reach,
        0.95,
    );
    let t_inf_98 = arrest_time(
        &res.history_t,
        &res.history_reach,
        res.l0,
        res.front_reach,
        0.98,
    );
    let t_scale = (res.l0 / GRAVITY).sqrt();
    let t_inf_n = t_inf_95 / t_scale;
    let t_inf_98_n = t_inf_98 / t_scale;
    let area_n = normalized_profile_area(&res.profile, res.grid.span, res.grid.dx, toe, h_max);

    if res.is_root {
        if let Some(dir) = &res.output_dir {
            let _ = std::fs::create_dir_all(dir);
            // 1. Final profile, 2. front kinematics history, 3. transient profiles.
            let _ = std::fs::write(
                format!("{dir}/profile.csv"),
                profile_csv(&res.grid, &res.profile),
            );
            let _ = std::fs::write(format!("{dir}/front_history.csv"), &res.front_history_csv);
            let _ = std::fs::write(format!("{dir}/transient_profiles.csv"), &res.transient_csv);
        }
    }

    let (runout_lo, runout_hi) = lube_runout_band(res.a);
    let (hinf_lo, hinf_hi) = lube_height_band(res.a);
    let (tinf_lo, tinf_hi) = lube_duration_band(res.a);
    let check_an = res.a > 2.8;

    let runout_ok = (runout_lo..=runout_hi).contains(&runout_n);
    let height_ok = (hinf_lo..=hinf_hi).contains(&hinf_n);
    let duration_ok = (tinf_lo..=tinf_hi).contains(&t_inf_n);
    let an_ok = !check_an || (LUBE_AN_BAND.0..=LUBE_AN_BAND.1).contains(&area_n);
    let arrested = res.max_speed < 0.5;
    let bounded = res.max_speed < 5.0 && res.max_t < 1.0;

    if res.is_root {
        println!("\n=== bench_lube2005_granular_collapse result ===");
        println!(
            "fluid particles: {}   L0 = {:.4} m   H0 = {:.4} m   a = H0/L0 = {:.2}",
            res.n_fluid, res.l0, res.h0, res.a
        );
        println!(
            "final time: {:.4} s (t_ref = 3.3*sqrt(H0/g) = {:.4} s)   toe = {:.4} m (reach = {:.4} m)",
            res.t_final, res.t_ref, toe, res.front_reach
        );
        println!(
            "runout (L_inf-L0)/L0:  {:.3}   band [{:.3}, {:.3}]  (Lube 2005 Eqs. 3-4)",
            runout_n, runout_lo, runout_hi
        );
        println!(
            "height H_inf/L0:       {:.3}   band [{:.3}, {:.3}]  (Lube 2005 Eqs. 6-7)",
            hinf_n, hinf_lo, hinf_hi
        );
        println!(
            "duration t_inf/sqrt(L0/g): {:.3} (t95={:.4}s, t98={:.4}s -> {:.3})   band [{:.3}, {:.3}]  (Lube 2005 Eq. 17: 3.3*a^0.5={:.3})",
            t_inf_n,
            t_inf_95,
            t_inf_98,
            t_inf_98_n,
            tinf_lo,
            tinf_hi,
            3.3 * res.a.sqrt()
        );
        println!(
            "profile area A_n:      {:.3}   {} (Lube 2005 Eq. 11: ~0.37 for a > 2.8)",
            area_n,
            if check_an {
                format!("band [{:.2}, {:.2}]", LUBE_AN_BAND.0, LUBE_AN_BAND.1)
            } else {
                "(diagnostic only for a <= 2.8)".to_string()
            }
        );
        println!(
            "max fluid speed:       {:.3e} m/s   max granular T: {:.3e} m^2/s^2",
            res.max_speed, res.max_t
        );
    }

    let matches_lube = runout_ok && height_ok && duration_ok && an_ok;
    let ok = if res.expect_reject {
        if res.is_root {
            println!("\n=== NEGATIVE CONTROL (expect = \"reject\") ===");
        }
        if !matches_lube {
            if res.is_root {
                println!(
                    "PASS: Lube 2005 band correctly REJECTED over-frictional control \
                     (runout={runout_n:.3}, height={hinf_n:.3}, t_inf={t_inf_n:.3})"
                );
            }
            true
        } else {
            if res.is_root {
                eprintln!("FAIL: negative control was NOT rejected by Lube 2005 band");
            }
            false
        }
    } else if matches_lube && arrested && bounded {
        if res.is_root {
            println!("PASS: matches Lube et al. (2005) PRE 72:041301 scaling & profile bands");
        }
        true
    } else {
        if res.is_root {
            eprintln!(
                "FAIL: runout_ok={runout_ok} ({runout_n:.3} vs [{runout_lo:.3},{runout_hi:.3}]), \
                 height_ok={height_ok} ({hinf_n:.3} vs [{hinf_lo:.3},{hinf_hi:.3}]), \
                 duration_ok={duration_ok} ({t_inf_n:.3} vs [{tinf_lo:.3},{tinf_hi:.3}]), \
                 an_ok={an_ok} ({area_n:.3}), arrested={arrested} ({:.2e}), bounded={bounded}",
                res.max_speed
            );
        }
        false
    };

    if !ok {
        std::process::exit(1);
    }
}
