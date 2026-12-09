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

#[derive(Clone)]
struct FrontSample {
    t: f64,
    t_over_tref: f64,
    x_front: f64,
    front_reach: f64,
    h_center: f64,
    h_max: f64,
    max_speed: f64,
    ke: f64,
}

#[derive(Clone)]
struct ProfileSnapshot {
    label: String,
    t: f64,
    t_over_tref: f64,
    profile: Vec<f64>,
}

/// Pre-allocated per-run diagnostic recorder (allocation-free in the hot loop
/// except at the ~8 discrete snapshot timestamps).
struct LubeRecorder {
    initialized: bool,
    l0: f64,
    h0: f64,
    a: f64,
    spacing: f64,
    dx_bin: f64,
    span: f64,
    nbins: usize,
    t_ref: f64,
    step: u64,
    next_snap_idx: usize,
    captured_freefall: bool,
    scratch_profile: Vec<f64>,
    front_history: Vec<FrontSample>,
    snapshots: Vec<ProfileSnapshot>,
}

impl Default for LubeRecorder {
    fn default() -> Self {
        Self {
            initialized: false,
            l0: DEFAULT_L0,
            h0: 2.0 * DEFAULT_L0,
            a: 2.0,
            spacing: DEFAULT_SPACING,
            dx_bin: DEFAULT_SPACING,
            span: 0.30,
            nbins: 150,
            t_ref: 0.32,
            step: 0,
            next_snap_idx: 0,
            captured_freefall: false,
            scratch_profile: Vec::new(),
            front_history: Vec::new(),
            snapshots: Vec::new(),
        }
    }
}

impl LubeRecorder {
    fn compute_state(
        &mut self,
        atoms: &Atom,
        sph: &SphAtom,
        comm: &CommResource,
    ) -> (f64, f64, f64, f64, f64, f64) {
        self.scratch_profile.fill(0.0);
        let n = atoms.nlocal() as usize;
        let half_dx = 0.5 * self.spacing;
        let mut front_reach = 0.0f64;
        let mut max_speed = 0.0f64;
        let mut ke = 0.0f64;

        for i in 0..n {
            if sph.is_boundary[i] > 0.5 {
                continue;
            }
            let x = atoms.pos[i][0];
            front_reach = front_reach.max(x.abs());
            let b = (((x + self.span) / self.dx_bin).floor() as isize)
                .clamp(0, (self.nbins - 1) as isize) as usize;
            let z_top = atoms.pos[i][2] + half_dx;
            if z_top > self.scratch_profile[b] {
                self.scratch_profile[b] = z_top;
            }
            let v = atoms.vel[i];
            let v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
            max_speed = max_speed.max(v2.sqrt());
            ke += 0.5 * atoms.mass[i] * v2;
        }

        if comm.size() > 1 {
            front_reach = -comm.all_reduce_min_f64(-front_reach);
            max_speed = -comm.all_reduce_min_f64(-max_speed);
            ke = comm.all_reduce_sum_f64(ke);
            for h in &mut self.scratch_profile {
                *h = -comm.all_reduce_min_f64(-*h);
            }
        }

        let h_toe = 0.5 * self.spacing;
        let x_front = contiguous_toe(&self.scratch_profile, self.span, self.dx_bin, h_toe);
        let h_max = self
            .scratch_profile
            .iter()
            .take(self.nbins)
            .copied()
            .fold(0.0f64, f64::max);
        let b_mid = (self.span / self.dx_bin).floor() as usize;
        let b_mid = b_mid.min(self.nbins - 1);
        let h_center = if b_mid > 0 {
            self.scratch_profile[b_mid].max(self.scratch_profile[b_mid - 1])
        } else {
            self.scratch_profile[b_mid]
        };
        (x_front, front_reach, h_center, h_max, max_speed, ke)
    }
}

fn setup_recorder(
    config: Res<Config>,
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    comm: Res<CommResource>,
    mut rec: ResMut<LubeRecorder>,
) {
    let (l0, h0, spacing) = column_geometry(&config);
    let a = h0 / l0;
    let dx_bin = spacing;
    let span = domain_span(&config) - dx_bin;
    let nbins = ((2.0 * span / dx_bin).round() as usize).max(2);
    let t_ref = 3.3 * (h0 / GRAVITY).sqrt();

    rec.initialized = true;
    rec.l0 = l0;
    rec.h0 = h0;
    rec.a = a;
    rec.spacing = spacing;
    rec.dx_bin = dx_bin;
    rec.span = span;
    rec.nbins = nbins;
    rec.t_ref = t_ref;
    rec.step = 0;
    rec.next_snap_idx = 0;
    rec.captured_freefall = false;
    rec.scratch_profile = vec![0.0; nbins];
    rec.front_history.clear();
    rec.snapshots.clear();

    let sph = registry.expect::<SphAtom>("lube setup snapshot");
    let (x_front, front_reach, h_center, h_max, max_speed, ke) =
        rec.compute_state(&atoms, &sph, &comm);
    rec.front_history.push(FrontSample {
        t: 0.0,
        t_over_tref: 0.0,
        x_front,
        front_reach,
        h_center,
        h_max,
        max_speed,
        ke,
    });
    let init_profile = rec.scratch_profile.clone();
    rec.snapshots.push(ProfileSnapshot {
        label: "T0p00".to_string(),
        t: 0.0,
        t_over_tref: 0.0,
        profile: init_profile,
    });
}

fn record_step(
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    comm: Res<CommResource>,
    mut rec: ResMut<LubeRecorder>,
) {
    if !rec.initialized {
        return;
    }
    rec.step += 1;
    let t = rec.step as f64 * atoms.dt;
    let t_over_tref = t / rec.t_ref;

    let want_history = rec.step.is_multiple_of(SAMPLE_INTERVAL_STEPS);
    let want_snap = rec.next_snap_idx < SNAPSHOT_T_FRACS.len()
        && t_over_tref >= SNAPSHOT_T_FRACS[rec.next_snap_idx];
    let want_freefall = !rec.captured_freefall && t >= FREEFALL_CHECK_TIME_S;

    if !want_history && !want_snap && !want_freefall {
        return;
    }

    let sph = registry.expect::<SphAtom>("lube record_step");
    let (x_front, front_reach, h_center, h_max, max_speed, ke) =
        rec.compute_state(&atoms, &sph, &comm);

    if want_history {
        rec.front_history.push(FrontSample {
            t,
            t_over_tref,
            x_front,
            front_reach,
            h_center,
            h_max,
            max_speed,
            ke,
        });
    }
    if want_snap {
        let frac = SNAPSHOT_T_FRACS[rec.next_snap_idx];
        let label = format!("T{:.2}", frac).replace('.', "p");
        let snap_profile = rec.scratch_profile.clone();
        rec.snapshots.push(ProfileSnapshot {
            label,
            t,
            t_over_tref,
            profile: snap_profile,
        });
        rec.next_snap_idx += 1;
    }
    if want_freefall {
        let ff_profile = rec.scratch_profile.clone();
        rec.snapshots.push(ProfileSnapshot {
            label: "t83ms".to_string(),
            t,
            t_over_tref,
            profile: ff_profile,
        });
        rec.captured_freefall = true;
    }
}

/// Measure the contiguous monolayer deposit toe walking outward from `x = 0`
/// on both sides (`+x` and `-x`), stopping if two consecutive bins fall below
/// `h_toe = 0.5 * spacing`. Using `0.5 * spacing` captures resting monolayer
/// particles (whose top surface `z + 0.5*spacing` sits at `0.85–0.98 * spacing`
/// under weak compressibility) while the 2-bin gap guard rejects isolated
/// ballistic stragglers.
fn contiguous_toe(profile: &[f64], span: f64, dx_bin: f64, h_toe: f64) -> f64 {
    let nbins = profile.len();
    let mid = (span / dx_bin).floor() as usize;
    let mid = mid.min(nbins.saturating_sub(1));

    let mut toe_pos = 0.0f64;
    let mut gap = 0usize;
    for (b, &h) in profile.iter().enumerate().take(nbins).skip(mid) {
        let x = -span + (b as f64 + 0.5) * dx_bin;
        if h >= h_toe {
            toe_pos = x.abs();
            gap = 0;
        } else {
            gap += 1;
            if gap >= 2 {
                break;
            }
        }
    }

    let mut toe_neg = 0.0f64;
    gap = 0;
    for b in (0..mid).rev() {
        let x = -span + (b as f64 + 0.5) * dx_bin;
        if profile[b] >= h_toe {
            toe_neg = x.abs();
            gap = 0;
        } else {
            gap += 1;
            if gap >= 2 {
                break;
            }
        }
    }

    toe_pos.max(toe_neg)
}

/// Compute normalized cross-sectional area `A_n = int_0^1 (h(x)/h_inf) d(x/d_inf)`
/// using the symmetric average of `x >= 0` and `x <= 0` profiles (Lube 2005 Eq. 11).
fn normalized_profile_area(profile: &[f64], span: f64, dx_bin: f64, toe: f64, h_max: f64) -> f64 {
    if toe <= 0.0 || h_max <= 0.0 {
        return 0.0;
    }
    // Integrate full symmetric deposit area int_{-toe}^{+toe} h(x) dx and divide
    // by (2 * toe * h_max), which equals int_0^1 (h_sym(x)/h_max) d(x/toe).
    let mut area = 0.0;
    for (b, &h) in profile.iter().enumerate() {
        let x = -span + (b as f64 + 0.5) * dx_bin;
        if x.abs() <= toe + 0.5 * dx_bin {
            area += h * dx_bin;
        }
    }
    area / (2.0 * toe * h_max)
}

/// Measure collapse duration `t_inf` as the first timestamp where the
/// continuous front excursion `front_reach(t) - L_0` reaches `frac` (e.g. 0.95)
/// of its final excursion `front_reach_inf - L_0` (avoids 4 mm bin quantization
/// jitter in the arrest-time measurement).
fn measure_arrest_time(history: &[FrontSample], l0: f64, reach_inf: f64, frac: f64) -> f64 {
    let dx_inf = reach_inf - l0;
    if dx_inf <= 0.0 {
        return 0.0;
    }
    let target_x = l0 + frac * dx_inf;
    for s in history {
        if s.front_reach >= target_x {
            return s.t;
        }
    }
    history.last().map(|s| s.t).unwrap_or(0.0)
}

fn main() {
    let mut app = App::new();
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);

    app.add_resource(LubeRecorder::default());
    app.add_setup_system(setup_recorder, ScheduleSetupSet::PostSetup);
    app.add_update_system(record_step, ParticleSimScheduleSet::PostFinalIntegration);

    struct FinalResult {
        is_root: bool,
        l0: f64,
        h0: f64,
        a: f64,
        spacing: f64,
        dx_bin: f64,
        span: f64,
        nbins: usize,
        t_final: f64,
        t_ref: f64,
        profile: Vec<f64>,
        front_reach: f64,
        max_speed: f64,
        max_t: f64,
        n_fluid: usize,
        output_dir: Option<String>,
        expect_reject: bool,
        front_history: Vec<FrontSample>,
        snapshots: Vec<ProfileSnapshot>,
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
        let comm = app.get_resource_ref::<CommResource>().expect("CommResource");
        let rec = app
            .get_resource_ref::<LubeRecorder>()
            .expect("LubeRecorder");

        let t_final = rec.step as f64 * atoms.dt;
        let n = atoms.nlocal() as usize;
        let half_dx = 0.5 * rec.spacing;
        let mut final_profile = vec![0.0f64; rec.nbins];
        let mut front_reach = 0.0f64;
        let mut max_speed = 0.0f64;
        let mut max_t = 0.0f64;
        let mut n_fluid = 0usize;
        for i in 0..n {
            if sph.is_boundary[i] > 0.5 {
                continue;
            }
            n_fluid += 1;
            let x = atoms.pos[i][0];
            front_reach = front_reach.max(x.abs());
            let b = (((x + rec.span) / rec.dx_bin).floor() as isize)
                .clamp(0, (rec.nbins - 1) as isize) as usize;
            final_profile[b] = final_profile[b].max(atoms.pos[i][2] + half_dx);
            let v = atoms.vel[i];
            max_speed = max_speed.max((v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt());
            max_t = max_t.max(sph.temperature[i]);
        }
        if comm.size() > 1 {
            n_fluid = comm.all_reduce_sum_f64(n_fluid as f64).round() as usize;
            front_reach = -comm.all_reduce_min_f64(-front_reach);
            max_speed = -comm.all_reduce_min_f64(-max_speed);
            max_t = -comm.all_reduce_min_f64(-max_t);
            for h in &mut final_profile {
                *h = -comm.all_reduce_min_f64(-*h);
            }
        }

        let t_over_tref = t_final / rec.t_ref;
        let mut snapshots = rec.snapshots.clone();
        snapshots.push(ProfileSnapshot {
            label: "final".to_string(),
            t: t_final,
            t_over_tref,
            profile: final_profile.clone(),
        });

        let output_dir = app
            .get_resource_ref::<Input>()
            .and_then(|i| i.output_dir.clone());

        *slot_clone.borrow_mut() = Some(FinalResult {
            is_root: comm.rank() == 0,
            l0: rec.l0,
            h0: rec.h0,
            a: rec.a,
            spacing: rec.spacing,
            dx_bin: rec.dx_bin,
            span: rec.span,
            nbins: rec.nbins,
            t_final,
            t_ref: rec.t_ref,
            profile: final_profile,
            front_reach,
            max_speed,
            max_t,
            n_fluid,
            output_dir,
            expect_reject: expect_reject(&config),
            front_history: rec.front_history.clone(),
            snapshots,
        });
    });

    app.start();

    let res = final_slot
        .borrow_mut()
        .take()
        .expect("cleanup must populate FinalResult");

    let bin_x = |b: usize| -> f64 { -res.span + (b as f64 + 0.5) * res.dx_bin };
    let h_max = res.profile.iter().cloned().fold(0.0, f64::max);
    let h_toe = 0.5 * res.spacing;
    let toe = contiguous_toe(&res.profile, res.span, res.dx_bin, h_toe);

    let runout_n = (toe - res.l0) / res.l0;
    let hinf_n = h_max / res.l0;
    let t_inf_95 = measure_arrest_time(&res.front_history, res.l0, res.front_reach, 0.95);
    let t_inf_98 = measure_arrest_time(&res.front_history, res.l0, res.front_reach, 0.98);
    let t_scale = (res.l0 / GRAVITY).sqrt();
    let t_inf_n = t_inf_95 / t_scale;
    let t_inf_98_n = t_inf_98 / t_scale;
    let area_n = normalized_profile_area(&res.profile, res.span, res.dx_bin, toe, h_max);

    if res.is_root {
        if let Some(dir) = &res.output_dir {
            let _ = std::fs::create_dir_all(dir);

            // 1. Final profile CSV
            let mut s = String::from("x,h\n");
            for (b, &h) in res.profile.iter().enumerate().take(res.nbins) {
                s.push_str(&format!("{:.5},{:.5}\n", bin_x(b), h));
            }
            let _ = std::fs::write(format!("{dir}/profile.csv"), s);

            // 2. Front kinematics history CSV
            let mut fh = String::from(
                "t,t_over_tref,x_front,front_reach,dx_norm,h_center,h_max,max_speed,ke\n",
            );
            for sample in &res.front_history {
                let dx_norm = (sample.x_front - res.l0) / res.l0;
                fh.push_str(&format!(
                    "{:.5},{:.5},{:.5},{:.5},{:.5},{:.5},{:.5},{:.5e},{:.5e}\n",
                    sample.t,
                    sample.t_over_tref,
                    sample.x_front,
                    sample.front_reach,
                    dx_norm,
                    sample.h_center,
                    sample.h_max,
                    sample.max_speed,
                    sample.ke
                ));
            }
            let _ = std::fs::write(format!("{dir}/front_history.csv"), fh);

            // 3. Transient profiles CSV
            let mut tp = String::from("label,t,t_over_tref,x,h\n");
            for snap in &res.snapshots {
                for (b, &h) in snap.profile.iter().enumerate().take(res.nbins) {
                    tp.push_str(&format!(
                        "{},{:.5},{:.5},{:.5},{:.5}\n",
                        snap.label,
                        snap.t,
                        snap.t_over_tref,
                        bin_x(b),
                        h
                    ));
                }
            }
            let _ = std::fs::write(format!("{dir}/transient_profiles.csv"), tp);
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
