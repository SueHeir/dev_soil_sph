//! Free-surface height profile and front-kinematics diagnostics.
//!
//! A reusable probe for any SPH run whose mobile material spreads along `x`
//! over a fixed base (dam breaks, slumps, spreading layers, collapse tests).
//! It bins the mobile (non-boundary) particles onto a uniform 1-D grid
//! `x ∈ [-span, +span]` and records, per bin, the highest particle top
//! surface `z + surface_offset`. From that height profile it derives the
//! front position, the peak and centre heights, and integral shape measures.
//!
//! Two layers, usable independently:
//!
//! * **Pure kernels** (substrate-free, slice-in / scalar-out, no allocation):
//!   [`ProfileGrid`], [`accumulate_surface_profile`], [`contiguous_toe`],
//!   [`outermost_toe`], [`normalized_profile_area`], [`profile_center_height`],
//!   [`arrest_time`]. They take structure-of-arrays columns so the same loops
//!   map one-to-one onto a future device path (per-bin max is an order-free
//!   reduction; the only sum, kinetic energy, is a per-rank scalar).
//! * **Plugin** ([`FreeSurfaceProfilePlugin`]): a recorder resource
//!   ([`FreeSurfaceProfiler`]) that captures an initial state at
//!   `PostSetup`, samples a front-kinematics history every
//!   `sample_interval_steps`, and stores one-shot profile snapshots at
//!   requested (optionally normalized) times. History columns and snapshot
//!   storage are reserved at setup, so the per-step path does not allocate
//!   as long as the reserved capacity is not exceeded.
//!
//! ## MPI
//!
//! Every reduction is either a max (order-independent, hence bit-exact for any
//! decomposition) or the scalar sum of the kinetic energy (identical up to
//! floating-point summation order). The per-bin profile max, front reach,
//! peak speed, peak temperature and mobile-particle count are therefore
//! decomposition-invariant for identical particle states.

use std::fmt::Write as _;

use grass_app::prelude::*;
use grass_scheduler::prelude::*;
use soil_core::{Atom, AtomDataRegistry, CommResource, Config, ParticleSimScheduleSet};
use soil_sph_atom::SphAtom;

// ── Pure kernels ─────────────────────────────────────────────────────────────

/// Uniform 1-D binning grid over `x ∈ [-span, +span]` with bin width `dx`.
///
/// `nbins` is explicit (not derived) so callers can reproduce existing
/// bin counts exactly; out-of-range positions clamp into the end bins.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ProfileGrid {
    /// Half-width of the binned interval; bin 0 starts at `x = -span`.
    pub span: f64,
    /// Bin width.
    pub dx: f64,
    /// Number of bins (at least 1).
    pub nbins: usize,
}

/// Whole bins between `-span` and the centre; round-off below a whole number does not drop one.
#[inline]
fn centre_bin(span: f64, dx: f64) -> usize {
    (span / dx + 1.0e-6).floor() as usize
}

impl ProfileGrid {
    /// Grid with an explicit bin count.
    pub fn new(span: f64, dx: f64, nbins: usize) -> Self {
        assert!(nbins >= 1, "ProfileGrid needs at least one bin");
        assert!(dx > 0.0, "ProfileGrid bin width must be positive");
        Self { span, dx, nbins }
    }

    /// Bin index containing `x` (floor), clamped to `[0, nbins-1]`.
    #[inline]
    pub fn bin_of(&self, x: f64) -> usize {
        (((x + self.span) / self.dx).floor() as isize).clamp(0, (self.nbins - 1) as isize) as usize
    }

    /// Centre coordinate of bin `b`.
    #[inline]
    pub fn bin_center(&self, b: usize) -> f64 {
        -self.span + (b as f64 + 0.5) * self.dx
    }

    /// Index of the bin whose lower edge is the first at or right of `x = 0`.
    #[inline]
    pub fn mid_bin(&self) -> usize {
        centre_bin(self.span, self.dx).min(self.nbins - 1)
    }
}

/// Rank-local (or global, after [`reduce_surface_sample`]) scalar diagnostics
/// gathered alongside the height profile.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SurfaceSample {
    /// Largest `|x|` of any mobile particle (includes detached stragglers).
    pub front_reach: f64,
    /// Largest mobile-particle speed.
    pub max_speed: f64,
    /// Kinetic energy `Σ ½ m |v|²` of the mobile particles.
    pub kinetic_energy: f64,
    /// Largest per-particle scalar `temperature` column among mobile particles.
    pub max_temperature: f64,
    /// Number of mobile particles.
    pub n_mobile: usize,
}

/// Bin the first `n` particles into `profile` (max of `z + surface_offset`
/// per bin) and gather the scalar [`SurfaceSample`]. Particles with
/// `is_boundary[i] > 0.5` are skipped. `profile` is **not** cleared here so
/// callers can accumulate several particle sets; it must have `grid.nbins`
/// entries. Rank-local: no communication.
#[allow(clippy::too_many_arguments)]
pub fn accumulate_surface_profile(
    grid: &ProfileGrid,
    surface_offset: f64,
    pos: &[[f64; 3]],
    vel: &[[f64; 3]],
    mass: &[f64],
    is_boundary: &[f64],
    temperature: &[f64],
    n: usize,
    profile: &mut [f64],
) -> SurfaceSample {
    debug_assert_eq!(profile.len(), grid.nbins);
    let mut s = SurfaceSample::default();
    for i in 0..n {
        if is_boundary[i] > 0.5 {
            continue;
        }
        s.n_mobile += 1;
        let x = pos[i][0];
        s.front_reach = s.front_reach.max(x.abs());
        let b = grid.bin_of(x);
        let z_top = pos[i][2] + surface_offset;
        if z_top > profile[b] {
            profile[b] = z_top;
        }
        let v = vel[i];
        let v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        s.max_speed = s.max_speed.max(v2.sqrt());
        s.kinetic_energy += 0.5 * mass[i] * v2;
        s.max_temperature = s.max_temperature.max(temperature[i]);
    }
    s
}

/// Reduce a rank-local sample and profile to global values in place
/// (max for extrema and per-bin heights, sum for energy and count). No-op on
/// a single rank.
pub fn reduce_surface_sample(comm: &CommResource, s: &mut SurfaceSample, profile: &mut [f64]) {
    if comm.size() <= 1 {
        return;
    }
    s.n_mobile = comm.all_reduce_sum_f64(s.n_mobile as f64).round() as usize;
    s.front_reach = -comm.all_reduce_min_f64(-s.front_reach);
    s.max_speed = -comm.all_reduce_min_f64(-s.max_speed);
    s.kinetic_energy = comm.all_reduce_sum_f64(s.kinetic_energy);
    s.max_temperature = -comm.all_reduce_min_f64(-s.max_temperature);
    for h in profile.iter_mut() {
        *h = -comm.all_reduce_min_f64(-*h);
    }
}

/// Contiguous front ("toe") distance from `x = 0`.
///
/// Walks outward from the mid bin on both sides and returns the largest
/// `|x_bin|` reached with `h ≥ h_toe` before two consecutive bins fall below
/// `h_toe`. The two-bin gap guard rejects isolated detached particles while a
/// single empty bin inside the deposit is tolerated.
pub fn contiguous_toe(profile: &[f64], span: f64, dx_bin: f64, h_toe: f64) -> f64 {
    let nbins = profile.len();
    let mid = centre_bin(span, dx_bin).min(nbins.saturating_sub(1));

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

/// Outermost front distance: largest `|x_bin|` over **all** bins with
/// `h ≥ h_toe` (no contiguity requirement — a detached particle pile counts).
pub fn outermost_toe(profile: &[f64], span: f64, dx_bin: f64, h_toe: f64) -> f64 {
    profile
        .iter()
        .enumerate()
        .filter(|&(_, &h)| h >= h_toe)
        .map(|(b, _)| (-span + (b as f64 + 0.5) * dx_bin).abs())
        .fold(0.0, f64::max)
}

/// Normalized cross-sectional area of a symmetric deposit:
/// `∫_{-toe}^{+toe} h dx / (2 · toe · h_max)`, which equals
/// `∫_0^1 (h_sym / h_max) d(x / toe)` for the symmetric average profile.
/// Returns 0 for a degenerate deposit (`toe ≤ 0` or `h_max ≤ 0`).
pub fn normalized_profile_area(
    profile: &[f64],
    span: f64,
    dx_bin: f64,
    toe: f64,
    h_max: f64,
) -> f64 {
    if toe <= 0.0 || h_max <= 0.0 {
        return 0.0;
    }
    let mut area = 0.0;
    for (b, &h) in profile.iter().enumerate() {
        let left = (-span + b as f64 * dx_bin).max(-toe);
        let right = (-span + (b + 1) as f64 * dx_bin).min(toe);
        if right > left {
            area += h * (right - left);
        }
    }
    area / (2.0 * toe * h_max)
}

/// Peak height of a profile (0 for an empty profile).
pub fn profile_max(profile: &[f64]) -> f64 {
    profile.iter().copied().fold(0.0f64, f64::max)
}

/// Height at the centre line: the larger of the two bins adjacent to `x = 0`.
pub fn profile_center_height(profile: &[f64], grid: &ProfileGrid) -> f64 {
    let b_mid = grid.mid_bin();
    if b_mid > 0 {
        profile[b_mid].max(profile[b_mid - 1])
    } else {
        profile[b_mid]
    }
}

/// Arrest time from a front-reach history (SoA columns `t`, `reach`).
///
/// Returns the first `t` at which `reach ≥ x0 + frac · (reach_inf − x0)`,
/// i.e. when the front has covered `frac` of its final excursion. Measuring
/// on the continuous `reach` rather than a binned front avoids bin
/// quantization jitter. Returns 0 if there is no outward excursion, and the
/// last sample time if the threshold is never reached.
pub fn arrest_time(t: &[f64], reach: &[f64], x0: f64, reach_inf: f64, frac: f64) -> f64 {
    debug_assert_eq!(t.len(), reach.len());
    let dx_inf = reach_inf - x0;
    if dx_inf <= 0.0 {
        return 0.0;
    }
    let target_x = x0 + frac * dx_inf;
    for (ti, ri) in t.iter().zip(reach) {
        if *ri >= target_x {
            return *ti;
        }
    }
    t.last().copied().unwrap_or(0.0)
}

// ── Recorder plugin ──────────────────────────────────────────────────────────

/// One-shot profile snapshot request, fired at the first step where
/// `t / time_scale ≥ at`. Use `time_scale = 1.0` for an absolute time.
#[derive(Clone, Debug, PartialEq)]
pub struct SnapshotRequest {
    /// Label written alongside the snapshot.
    pub label: String,
    /// Trigger value in units of `time_scale`.
    pub at: f64,
    /// Time unit for `at` (e.g. a characteristic flow time).
    pub time_scale: f64,
}

/// Recorder configuration, built from the run's [`Config`] at setup.
#[derive(Clone, Debug, PartialEq)]
pub struct FreeSurfaceProfileConfig {
    /// Binning grid.
    pub grid: ProfileGrid,
    /// Offset added to particle `z` to obtain the free-surface height
    /// (typically half the particle spacing).
    pub surface_offset: f64,
    /// Height threshold for the contiguous front ([`contiguous_toe`]).
    pub toe_threshold: f64,
    /// Reference time; history and snapshots also store `t / time_ref`.
    pub time_ref: f64,
    /// History sample interval in steps (0 disables the periodic history).
    pub sample_interval_steps: u64,
    /// Label of the snapshot captured at setup (`None` = no initial snapshot).
    pub initial_snapshot: Option<String>,
    /// One-shot snapshot requests, checked in order every step.
    pub snapshots: Vec<SnapshotRequest>,
    /// Number of history rows to reserve at setup (beyond this the history
    /// still grows, but then allocates).
    pub history_capacity: usize,
}

/// Global (rank-reduced) front-kinematics state for one instant.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct FrontState {
    /// Contiguous front ([`contiguous_toe`] with `toe_threshold`).
    pub x_front: f64,
    /// Scalar diagnostics (reach, speeds, energy, count).
    pub sample: SurfaceSample,
    /// Height at the centre line.
    pub h_center: f64,
    /// Peak height.
    pub h_max: f64,
}

/// What is due at a step, as reported by [`FreeSurfaceProfiler::tick`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DueRecord {
    /// Physical time `step · dt`.
    pub t: f64,
    /// `t / time_ref`.
    pub t_norm: f64,
    /// A history row is due.
    pub history: bool,
    /// At least one snapshot request fired.
    pub snapshot: bool,
}

/// Structure-of-arrays front-kinematics history.
#[derive(Clone, Debug, Default)]
pub struct FrontHistory {
    pub t: Vec<f64>,
    pub t_norm: Vec<f64>,
    pub x_front: Vec<f64>,
    pub front_reach: Vec<f64>,
    pub h_center: Vec<f64>,
    pub h_max: Vec<f64>,
    pub max_speed: Vec<f64>,
    pub kinetic_energy: Vec<f64>,
}

impl FrontHistory {
    fn reserve(&mut self, n: usize) {
        for c in [
            &mut self.t,
            &mut self.t_norm,
            &mut self.x_front,
            &mut self.front_reach,
            &mut self.h_center,
            &mut self.h_max,
            &mut self.max_speed,
            &mut self.kinetic_energy,
        ] {
            c.clear();
            c.reserve(n);
        }
    }

    fn push(&mut self, t: f64, t_norm: f64, s: &FrontState) {
        self.t.push(t);
        self.t_norm.push(t_norm);
        self.x_front.push(s.x_front);
        self.front_reach.push(s.sample.front_reach);
        self.h_center.push(s.h_center);
        self.h_max.push(s.h_max);
        self.max_speed.push(s.sample.max_speed);
        self.kinetic_energy.push(s.sample.kinetic_energy);
    }

    /// Number of samples.
    pub fn len(&self) -> usize {
        self.t.len()
    }

    /// `true` when no sample has been recorded.
    pub fn is_empty(&self) -> bool {
        self.t.is_empty()
    }
}

/// Snapshot store: labels/times plus one flat `nbins`-stride profile buffer.
#[derive(Clone, Debug, Default)]
pub struct ProfileSnapshots {
    pub label: Vec<String>,
    pub t: Vec<f64>,
    pub t_norm: Vec<f64>,
    /// Row-major `len() × nbins` heights.
    pub heights: Vec<f64>,
    nbins: usize,
}

impl ProfileSnapshots {
    fn reset(&mut self, nbins: usize, capacity: usize) {
        self.nbins = nbins;
        self.label.clear();
        self.t.clear();
        self.t_norm.clear();
        self.heights.clear();
        self.label.reserve(capacity);
        self.t.reserve(capacity);
        self.t_norm.reserve(capacity);
        self.heights.reserve(capacity * nbins);
    }

    /// Append a snapshot (`profile.len()` must equal the grid's `nbins`).
    pub fn push(&mut self, label: String, t: f64, t_norm: f64, profile: &[f64]) {
        assert_eq!(profile.len(), self.nbins, "snapshot length != nbins");
        self.label.push(label);
        self.t.push(t);
        self.t_norm.push(t_norm);
        self.heights.extend_from_slice(profile);
    }

    /// Number of snapshots.
    pub fn len(&self) -> usize {
        self.t.len()
    }

    /// `true` when no snapshot has been stored.
    pub fn is_empty(&self) -> bool {
        self.t.is_empty()
    }

    /// Height profile of snapshot `k`.
    pub fn profile(&self, k: usize) -> &[f64] {
        &self.heights[k * self.nbins..(k + 1) * self.nbins]
    }
}

type ConfigureFn = dyn Fn(&Config) -> FreeSurfaceProfileConfig + Send + Sync;

/// Recorder resource registered by [`FreeSurfaceProfilePlugin`].
#[derive(Default)]
pub struct FreeSurfaceProfiler {
    cfg: Option<FreeSurfaceProfileConfig>,
    step: u64,
    captured: Vec<bool>,
    scratch: Vec<f64>,
    history: FrontHistory,
    snapshots: ProfileSnapshots,
}

impl FreeSurfaceProfiler {
    /// Install a configuration and reserve all buffers. Clears prior data.
    pub fn configure(&mut self, cfg: FreeSurfaceProfileConfig) {
        let nbins = cfg.grid.nbins;
        let n_snap = cfg.snapshots.len() + usize::from(cfg.initial_snapshot.is_some()) + 1;
        self.step = 0;
        self.captured = vec![false; cfg.snapshots.len()];
        self.scratch = vec![0.0; nbins];
        self.history.reserve(cfg.history_capacity.max(1));
        self.snapshots.reset(nbins, n_snap);
        self.cfg = Some(cfg);
    }

    /// Active configuration (`None` before setup).
    pub fn config(&self) -> Option<&FreeSurfaceProfileConfig> {
        self.cfg.as_ref()
    }

    /// Steps recorded since setup.
    pub fn step(&self) -> u64 {
        self.step
    }

    /// Front-kinematics history.
    pub fn history(&self) -> &FrontHistory {
        &self.history
    }

    /// Stored profile snapshots.
    pub fn snapshots(&self) -> &ProfileSnapshots {
        &self.snapshots
    }

    /// Profile from the most recent measurement.
    pub fn last_profile(&self) -> &[f64] {
        &self.scratch
    }

    /// Measure the current global state into `profile` (cleared first).
    /// Collective: every rank must call it.
    pub fn measure_into(
        cfg: &FreeSurfaceProfileConfig,
        atoms: &Atom,
        sph: &SphAtom,
        comm: &CommResource,
        profile: &mut [f64],
    ) -> FrontState {
        profile.fill(0.0);
        let n = atoms.nlocal() as usize;
        let mut sample = accumulate_surface_profile(
            &cfg.grid,
            cfg.surface_offset,
            &atoms.pos,
            &atoms.vel,
            &atoms.mass,
            &sph.is_boundary,
            &sph.temperature,
            n,
            profile,
        );
        reduce_surface_sample(comm, &mut sample, profile);
        FrontState {
            x_front: contiguous_toe(profile, cfg.grid.span, cfg.grid.dx, cfg.toe_threshold),
            sample,
            h_center: profile_center_height(profile, &cfg.grid),
            h_max: profile_max(profile),
        }
    }

    fn measure(&mut self, atoms: &Atom, sph: &SphAtom, comm: &CommResource) -> FrontState {
        let cfg = self
            .cfg
            .as_ref()
            .expect("FreeSurfaceProfiler not configured");
        Self::measure_into(cfg, atoms, sph, comm, &mut self.scratch)
    }

    /// Capture the `t = 0` state (history row + optional initial snapshot).
    pub fn capture_initial(&mut self, atoms: &Atom, sph: &SphAtom, comm: &CommResource) {
        self.step = 0;
        let state = self.measure(atoms, sph, comm);
        self.history.push(0.0, 0.0, &state);
        let label = self.cfg.as_ref().and_then(|c| c.initial_snapshot.clone());
        if let Some(label) = label {
            self.snapshots.push(label, 0.0, 0.0, &self.scratch);
        }
    }

    /// Advance the step counter and report what is due at `t = step · dt`.
    /// Returns `None` when nothing is due (no measurement needed).
    pub fn tick(&mut self, dt: f64) -> Option<DueRecord> {
        let cfg = self.cfg.as_ref()?;
        self.step += 1;
        let t = self.step as f64 * dt;
        let t_norm = t / cfg.time_ref;
        let history =
            cfg.sample_interval_steps > 0 && self.step.is_multiple_of(cfg.sample_interval_steps);
        let snapshot = cfg
            .snapshots
            .iter()
            .zip(&self.captured)
            .any(|(req, &done)| !done && t / req.time_scale >= req.at);
        (history || snapshot).then_some(DueRecord {
            t,
            t_norm,
            history,
            snapshot,
        })
    }

    /// Measure and store what [`tick`](Self::tick) reported as due.
    /// Collective: every rank must call it with the same `due`.
    pub fn record_due(&mut self, due: DueRecord, atoms: &Atom, sph: &SphAtom, comm: &CommResource) {
        let state = self.measure(atoms, sph, comm);
        if due.history {
            self.history.push(due.t, due.t_norm, &state);
        }
        if due.snapshot {
            let cfg = self.cfg.as_ref().expect("configured");
            for (k, req) in cfg.snapshots.iter().enumerate() {
                if !self.captured[k] && due.t / req.time_scale >= req.at {
                    self.snapshots
                        .push(req.label.clone(), due.t, due.t_norm, &self.scratch);
                    self.captured[k] = true;
                }
            }
        }
    }

    /// [`tick`](Self::tick) then, if anything is due, [`record_due`](Self::record_due).
    pub fn advance(&mut self, atoms: &Atom, sph: &SphAtom, comm: &CommResource) {
        if let Some(due) = self.tick(atoms.dt) {
            self.record_due(due, atoms, sph, comm);
        }
    }

    /// Write the history as CSV text:
    /// `t,t_over_tref,x_front,front_reach,dx_norm,h_center,h_max,max_speed,ke`
    /// with `dx_norm = (x_front - x_ref) / x_ref`.
    pub fn history_csv(&self, x_ref: f64) -> String {
        let h = &self.history;
        let mut s =
            String::from("t,t_over_tref,x_front,front_reach,dx_norm,h_center,h_max,max_speed,ke\n");
        for k in 0..h.len() {
            let dx_norm = (h.x_front[k] - x_ref) / x_ref;
            let _ = writeln!(
                s,
                "{:.5},{:.5},{:.5},{:.5},{:.5},{:.5},{:.5},{:.5e},{:.5e}",
                h.t[k],
                h.t_norm[k],
                h.x_front[k],
                h.front_reach[k],
                dx_norm,
                h.h_center[k],
                h.h_max[k],
                h.max_speed[k],
                h.kinetic_energy[k]
            );
        }
        s
    }

    /// Write snapshots as CSV text (`label,t,t_over_tref,x,h`), followed by
    /// an optional extra `(label, t, t_norm, profile)` row block.
    pub fn snapshots_csv(&self, extra: Option<(&str, f64, f64, &[f64])>) -> String {
        let cfg = self
            .cfg
            .as_ref()
            .expect("FreeSurfaceProfiler not configured");
        let mut s = String::from("label,t,t_over_tref,x,h\n");
        let mut block = |label: &str, t: f64, tn: f64, prof: &[f64]| {
            for (b, &h) in prof.iter().enumerate() {
                let _ = writeln!(
                    s,
                    "{},{:.5},{:.5},{:.5},{:.5}",
                    label,
                    t,
                    tn,
                    cfg.grid.bin_center(b),
                    h
                );
            }
        };
        for k in 0..self.snapshots.len() {
            block(
                &self.snapshots.label[k],
                self.snapshots.t[k],
                self.snapshots.t_norm[k],
                self.snapshots.profile(k),
            );
        }
        if let Some((label, t, tn, prof)) = extra {
            block(label, t, tn, prof);
        }
        s
    }
}

/// `x,h` CSV text for one profile on `grid`.
pub fn profile_csv(grid: &ProfileGrid, profile: &[f64]) -> String {
    let mut s = String::from("x,h\n");
    for (b, &h) in profile.iter().enumerate() {
        let _ = writeln!(s, "{:.5},{:.5}", grid.bin_center(b), h);
    }
    s
}

fn setup_free_surface_profiler(
    config: Res<Config>,
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    comm: Res<CommResource>,
    configure: Res<FreeSurfaceProfileConfigurator>,
    mut rec: ResMut<FreeSurfaceProfiler>,
) {
    rec.configure((configure.0)(&config));
    let sph = registry.expect::<SphAtom>("free-surface profiler setup");
    rec.capture_initial(&atoms, &sph, &comm);
}

fn record_free_surface_profile(
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    comm: Res<CommResource>,
    mut rec: ResMut<FreeSurfaceProfiler>,
) {
    // Steps with nothing due never touch the registry or communicate.
    let Some(due) = rec.tick(atoms.dt) else {
        return;
    };
    let sph = registry.expect::<SphAtom>("free-surface profiler step");
    rec.record_due(due, &atoms, &sph, &comm);
}

/// Resource holding the user's config builder.
pub struct FreeSurfaceProfileConfigurator(pub Box<ConfigureFn>);

/// Registers [`FreeSurfaceProfiler`], configures it from the run [`Config`]
/// at `PostSetup` (capturing the `t = 0` state), and records at
/// `PostFinalIntegration` every step.
///
/// ```rust,ignore
/// app.add_plugins(FreeSurfaceProfilePlugin::new(|cfg: &Config| FreeSurfaceProfileConfig {
///     grid: ProfileGrid::new(0.3, 0.004, 150),
///     surface_offset: 0.002, toe_threshold: 0.002, time_ref: 0.3,
///     sample_interval_steps: 250, initial_snapshot: Some("t0".into()),
///     snapshots: vec![], history_capacity: 256,
/// }));
/// ```
pub struct FreeSurfaceProfilePlugin {
    configure: std::sync::Mutex<Option<Box<ConfigureFn>>>,
}

impl FreeSurfaceProfilePlugin {
    /// Plugin whose recorder is configured by `configure(&Config)` at setup.
    pub fn new<F>(configure: F) -> Self
    where
        F: Fn(&Config) -> FreeSurfaceProfileConfig + Send + Sync + 'static,
    {
        Self {
            configure: std::sync::Mutex::new(Some(Box::new(configure))),
        }
    }
}

impl Plugin for FreeSurfaceProfilePlugin {
    fn build(&self, app: &mut App) {
        let f = self
            .configure
            .lock()
            .expect("FreeSurfaceProfilePlugin mutex")
            .take()
            .expect("FreeSurfaceProfilePlugin built twice");
        app.add_resource(FreeSurfaceProfileConfigurator(f));
        app.add_resource(FreeSurfaceProfiler::default());
        app.add_setup_system(setup_free_surface_profiler, ScheduleSetupSet::PostSetup);
        app.add_update_system(
            record_free_surface_profile,
            ParticleSimScheduleSet::PostFinalIntegration,
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn grid() -> ProfileGrid {
        ProfileGrid::new(0.1, 0.01, 20)
    }

    #[test]
    fn mid_bin_is_the_first_bin_right_of_the_centre() {
        // 0.145 / 0.005 and 0.177 / 0.003 round to just under 29 and 59.
        for (span, dx, mid) in [(0.145, 0.005, 29), (0.177, 0.003, 59), (0.176, 0.004, 44)] {
            let grid = ProfileGrid::new(span, dx, 2 * mid);
            assert_eq!(grid.mid_bin(), mid, "span {span}, dx {dx}");
            // A single tall bin just right of the centre is the centre height and the toe.
            let mut profile = vec![0.0; 2 * mid];
            profile[mid] = 1.0;
            assert_eq!(profile_center_height(&profile, &grid), 1.0);
            assert!((contiguous_toe(&profile, span, dx, 0.5) - 0.5 * dx).abs() < 1e-12);
        }
        assert_eq!(ProfileGrid::new(0.1, 0.03, 7).mid_bin(), 3);
    }

    #[test]
    fn bin_of_floor_and_clamp() {
        let g = grid();
        assert_eq!(g.bin_of(-0.1), 0);
        assert_eq!(g.bin_of(-0.0951), 0);
        assert_eq!(g.bin_of(0.0), 10);
        assert_eq!(g.bin_of(-1e-12), 9);
        assert_eq!(g.bin_of(-5.0), 0);
        assert_eq!(g.bin_of(5.0), 19);
        assert_eq!(g.bin_of(f64::NAN), 0);
        assert!((g.bin_center(10) - 0.005).abs() < 1e-15);
        assert_eq!(g.mid_bin(), 10);
    }

    #[test]
    fn bin_of_matches_truncating_cast_for_all_finite_x() {
        // The legacy column_collapse binning was `((x+span)/dx) as usize).min(n-1)`;
        // floor+clamp must agree with it everywhere (incl. negative side).
        let g = ProfileGrid::new(0.145, 0.005, 58);
        for k in -40_000..40_000 {
            let x = k as f64 * 1.3e-5;
            let legacy = (((x + g.span) / g.dx) as usize).min(g.nbins - 1);
            assert_eq!(g.bin_of(x), legacy, "x = {x}");
        }
    }

    #[test]
    fn accumulate_skips_boundary_and_keeps_max() {
        let g = grid();
        let pos = [
            [0.001, 0.0, 0.02],
            [0.002, 0.0, 0.05],
            [0.03, 0.0, 0.5],
            [-0.05, 0.0, 0.01],
        ];
        let vel = [
            [1.0, 0.0, 0.0],
            [0.0, 2.0, 0.0],
            [0.0, 0.0, 9.0],
            [0.0, 0.0, -3.0],
        ];
        let mass = [1.0, 2.0, 1.0, 1.0];
        let bnd = [0.0, 0.0, 1.0, 0.0];
        let temp = [0.1, 0.3, 9.0, 0.2];
        let mut p = vec![0.0; g.nbins];
        let s = accumulate_surface_profile(&g, 0.005, &pos, &vel, &mass, &bnd, &temp, 4, &mut p);
        assert_eq!(s.n_mobile, 3);
        assert_eq!(s.front_reach, 0.05);
        assert_eq!(s.max_speed, 3.0);
        assert_eq!(s.kinetic_energy, 0.5 + 4.0 + 4.5);
        assert_eq!(s.max_temperature, 0.3);
        assert_eq!(p[10], 0.055);
        assert_eq!(p[g.bin_of(-0.05)], 0.015);
        assert_eq!(
            p[g.bin_of(0.03)],
            0.0,
            "boundary particle must not enter profile"
        );
        // `n` limits the loop (ghosts beyond nlocal are ignored).
        let mut p2 = vec![0.0; g.nbins];
        let s2 = accumulate_surface_profile(&g, 0.0, &pos, &vel, &mass, &bnd, &temp, 1, &mut p2);
        assert_eq!(s2.n_mobile, 1);
    }

    #[test]
    fn split_accumulation_is_bit_identical_for_max_quantities() {
        // Emulates any rank decomposition: per-part accumulation then max/sum merge.
        let g = ProfileGrid::new(0.2, 0.004, 100);
        let n = 997;
        let mut pos = Vec::with_capacity(n);
        let mut vel = Vec::with_capacity(n);
        let mut seed = 12345u64;
        let mut rnd = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 11) as f64) / ((1u64 << 53) as f64)
        };
        for _ in 0..n {
            pos.push([0.4 * rnd() - 0.2, 0.0, 0.1 * rnd()]);
            vel.push([rnd() - 0.5, rnd() - 0.5, rnd() - 0.5]);
        }
        let mass = vec![1.0e-3; n];
        let bnd: Vec<f64> = (0..n)
            .map(|i| if i % 13 == 0 { 1.0 } else { 0.0 })
            .collect();
        let temp: Vec<f64> = (0..n).map(|i| (i as f64).sin().abs()).collect();
        let mut whole = vec![0.0; g.nbins];
        let sw =
            accumulate_surface_profile(&g, 0.002, &pos, &vel, &mass, &bnd, &temp, n, &mut whole);
        for parts in [2usize, 4, 7] {
            let mut merged = vec![0.0; g.nbins];
            let mut acc = SurfaceSample::default();
            let chunk = n.div_ceil(parts);
            for c in 0..parts {
                let lo = (c * chunk).min(n);
                let hi = ((c + 1) * chunk).min(n);
                let mut local = vec![0.0; g.nbins];
                let s = accumulate_surface_profile(
                    &g,
                    0.002,
                    &pos[lo..hi],
                    &vel[lo..hi],
                    &mass[lo..hi],
                    &bnd[lo..hi],
                    &temp[lo..hi],
                    hi - lo,
                    &mut local,
                );
                for (m, l) in merged.iter_mut().zip(&local) {
                    *m = f64::max(*m, *l);
                }
                acc.n_mobile += s.n_mobile;
                acc.front_reach = acc.front_reach.max(s.front_reach);
                acc.max_speed = acc.max_speed.max(s.max_speed);
                acc.max_temperature = acc.max_temperature.max(s.max_temperature);
                acc.kinetic_energy += s.kinetic_energy;
            }
            assert_eq!(
                merged, whole,
                "profile must be bit-identical for {parts} parts"
            );
            assert_eq!(acc.n_mobile, sw.n_mobile);
            assert_eq!(acc.front_reach, sw.front_reach);
            assert_eq!(acc.max_speed, sw.max_speed);
            assert_eq!(acc.max_temperature, sw.max_temperature);
            assert!((acc.kinetic_energy - sw.kinetic_energy).abs() <= 1e-14 * sw.kinetic_energy);
        }
    }

    #[test]
    fn contiguous_toe_rejects_detached_stragglers() {
        let g = grid();
        let mut p = vec![0.0; g.nbins];
        p[7..14].fill(0.02); // deposit over bins 7..=13
        p[18] = 0.02; // detached straggler on +x
        let toe = contiguous_toe(&p, g.span, g.dx, 0.01);
        assert!((toe - g.bin_center(13)).abs() < 1e-15);
        // Single empty bin inside the deposit is tolerated.
        p[15] = 0.02;
        let toe2 = contiguous_toe(&p, g.span, g.dx, 0.01);
        assert!((toe2 - g.bin_center(15)).abs() < 1e-15);
        // Outermost toe counts the straggler.
        assert!((outermost_toe(&p, g.span, g.dx, 0.01) - g.bin_center(18)).abs() < 1e-15);
        // Left side wins when it is further out.
        p[1] = 0.02;
        p[2..7].fill(0.02);
        assert!((contiguous_toe(&p, g.span, g.dx, 0.01) - g.bin_center(1).abs()).abs() < 1e-15);
        assert_eq!(contiguous_toe(&[0.0; 20], g.span, g.dx, 0.01), 0.0);
    }

    #[test]
    fn normalized_area_of_analytic_shapes() {
        // Rectangle: A_n = 1. Triangle (h = H(1-|x|/L)): A_n -> 1/2 as dx -> 0.
        let n = 2000;
        let g = ProfileGrid::new(1.0, 2.0 / n as f64, n);
        let toe = 0.5;
        let rect: Vec<f64> = (0..n)
            .map(|b| {
                if g.bin_center(b).abs() <= toe {
                    2.0
                } else {
                    0.0
                }
            })
            .collect();
        let an = normalized_profile_area(&rect, g.span, g.dx, toe, 2.0);
        assert!((an - 1.0).abs() < 2e-3, "rect A_n = {an}");
        let tri: Vec<f64> = (0..n)
            .map(|b| (3.0 * (1.0 - g.bin_center(b).abs() / toe)).max(0.0))
            .collect();
        let an = normalized_profile_area(&tri, g.span, g.dx, toe, 3.0);
        assert!((an - 0.5).abs() < 2e-3, "tri A_n = {an}");
        assert_eq!(normalized_profile_area(&tri, g.span, g.dx, 0.0, 3.0), 0.0);
        assert_eq!(normalized_profile_area(&tri, g.span, g.dx, toe, 0.0), 0.0);
    }

    #[test]
    fn arrest_time_threshold_and_edges() {
        let t = [0.0, 0.1, 0.2, 0.3, 0.4];
        let r = [1.0, 1.5, 1.9, 1.99, 2.0];
        assert_eq!(arrest_time(&t, &r, 1.0, 2.0, 0.95), 0.3);
        assert_eq!(arrest_time(&t, &r, 1.0, 2.0, 0.5), 0.1);
        assert_eq!(arrest_time(&t, &r, 1.0, 2.0, 1.01), 0.4);
        assert_eq!(arrest_time(&t, &r, 2.0, 2.0, 0.95), 0.0);
        assert_eq!(arrest_time(&[], &[], 1.0, 2.0, 0.95), 0.0);
    }

    #[test]
    fn center_height_and_max() {
        let g = grid();
        let mut p = vec![0.0; g.nbins];
        p[9] = 0.3;
        p[10] = 0.2;
        p[4] = 0.5;
        assert_eq!(profile_center_height(&p, &g), 0.3);
        assert_eq!(profile_max(&p), 0.5);
        let g1 = ProfileGrid::new(0.0, 0.01, 1);
        assert_eq!(profile_center_height(&[0.7], &g1), 0.7);
    }

    #[test]
    fn snapshot_store_and_csv_layout() {
        let mut rec = FreeSurfaceProfiler::default();
        rec.configure(FreeSurfaceProfileConfig {
            grid: ProfileGrid::new(0.01, 0.01, 2),
            surface_offset: 0.0,
            toe_threshold: 0.0,
            time_ref: 2.0,
            sample_interval_steps: 1,
            initial_snapshot: Some("T0".into()),
            snapshots: vec![],
            history_capacity: 4,
        });
        rec.snapshots.push("a".into(), 1.0, 0.5, &[0.1, 0.2]);
        rec.snapshots.push("b".into(), 2.0, 1.0, &[0.3, 0.4]);
        assert_eq!(rec.snapshots().profile(1), &[0.3, 0.4]);
        let csv = rec.snapshots_csv(Some(("final", 3.0, 1.5, &[0.5, 0.6])));
        let lines: Vec<&str> = csv.lines().collect();
        assert_eq!(lines[0], "label,t,t_over_tref,x,h");
        assert_eq!(lines[1], "a,1.00000,0.50000,-0.00500,0.10000");
        assert_eq!(lines[6], "final,3.00000,1.50000,0.00500,0.60000");
        assert_eq!(
            profile_csv(&ProfileGrid::new(0.01, 0.01, 2), &[0.1, 0.2]),
            "x,h\n-0.00500,0.10000\n0.00500,0.20000\n"
        );
    }
}

#[cfg(test)]
mod fleet_regression {
    use super::{contiguous_toe, normalized_profile_area};

    #[test]
    fn bin_center_toe_counts_only_half_of_each_end_bin() {
        let profile = [1.0, 2.0, 2.0, 1.0];
        let toe = contiguous_toe(&profile, 2.0, 1.0, 0.5);
        assert_eq!(toe, 1.5);
        // The central rectangle has area 4, the two shoulders together 1.
        assert_eq!(normalized_profile_area(&profile, 2.0, 1.0, toe, 2.0), 5.0 / 6.0);
    }

    #[test]
    fn full_width_toe_counts_both_shoulders_in_full() {
        let profile = [1.0, 2.0, 2.0, 1.0];
        assert_eq!(normalized_profile_area(&profile, 2.0, 1.0, 2.0, 2.0), 0.75);
    }

    #[test]
    fn flat_deposit_at_bin_center_toe_has_unit_area() {
        let profile = [2.0, 2.0];
        let toe = contiguous_toe(&profile, 1.0, 1.0, 0.5);
        assert_eq!(toe, 0.5);
        // A constant profile fills its bounding rectangle exactly.
        assert_eq!(normalized_profile_area(&profile, 1.0, 1.0, toe, 2.0), 1.0);
    }
}
