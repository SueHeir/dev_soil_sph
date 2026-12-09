//! DualSPHysics `12_FloatingWaves` / `CaseFloatingWavesVal2` parity benchmark:
//! a freely floating rectangular box in regular piston-generated waves, compared
//! against the Ren, He, Dong & Wen (2015) experiment (Applied Ocean Research
//! 50:1-12) motion record shipped with that DualSPHysics case.
//!
//! Physics stack (all from `soil_sph_physics`, nothing new in this example):
//! Tait WCSPH (`ConstitutiveModel::Newtonian`), Marrone δ-SPH density diffusion,
//! Morris laminar viscosity, Adami et al. (2012) wall extrapolation including the
//! moving-wall acceleration term, and `SphRigidBodyPlugin` (quaternion 6-DOF
//! rigid body) for both the floating box and the kinematic piston paddle.
//!
//! What this example adds (benchmark-local, see README "Harvest"):
//! - `piston_drive`: Madsen (1971) 2nd-order piston paddle motion (DualSPHysics
//!   `<piston><waveorder value="2">`), applied by prescribing the velocity of a
//!   kinematic `SphRigidBody` so that its displacement is exact at every step.
//! - `planar_constraint`: restricts the box to the 3 in-plane DOF (surge, heave,
//!   pitch) of the quasi-2-D (periodic-y) flume, matching the 2-D DualSPHysics case.
//! - `sponge`: velocity damping zone replacing DualSPHysics' dissipative beach.
//! - `recorder`: body motion, wave gauges, mass and energy budget.
//!
//! Geometry (metres, DualSPHysics `CaseFloatingWavesVal2_Def.xml`): piston face at
//! `x = 0.2`; still-water depth `d = 0.4`; box `x ∈ [1.85, 2.15]`, `z ∈ [0.3, 0.5]`
//! (0.3 m long × 0.2 m high), relative density 0.5, centre of mass `(2.0, 0.405)`.
//!
//! Run:
//!   cargo run --release --features mpi_backend --example bench_dualsphysics_floating_box -- \
//!       examples/bench_dualsphysics_floating_box/config_coarse.toml

use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::Instant;

use soil_sph_core::prelude::*;

/// Still-water depth `d` (m), DualSPHysics `<depth value="0.4">`.
const DEPTH: f64 = 0.4;
/// Standard gravity used by both DualSPHysics case and our `[gravity]` block.
const G: f64 = 9.81;

fn cfg_f64(config: &Config, section: &str, key: &str, default: f64) -> f64 {
    config
        .table
        .get(section)
        .and_then(|v| v.as_table())
        .and_then(|t| t.get(key))
        .and_then(|v| v.as_float().or_else(|| v.as_integer().map(|i| i as f64)))
        .unwrap_or(default)
}

fn cfg_str(config: &Config, section: &str, key: &str) -> Option<String> {
    config
        .table
        .get(section)
        .and_then(|v| v.as_table())
        .and_then(|t| t.get(key))
        .and_then(|v| v.as_str())
        .map(|s| s.to_string())
}

// ── Piston wavemaker theory ──────────────────────────────────────────────────

/// Solve the linear dispersion relation `ω² = g k tanh(k d)` for `k` (Newton).
fn wavenumber(omega: f64, depth: f64) -> f64 {
    let mut k = omega * omega / G; // deep-water guess
    for _ in 0..100 {
        let th = (k * depth).tanh();
        let f = G * k * th - omega * omega;
        let df = G * th + G * k * depth * (1.0 - th * th);
        let dk = f / df;
        k -= dk;
        if dk.abs() < 1.0e-15 * k {
            break;
        }
    }
    k
}

/// Madsen (1971) second-order piston wavemaker:
/// `X(t) = (S₀/2) sin ωt + [H²/(32 d)] (3 cosh kd / sinh³ kd − 2/m₁) sin 2ωt`,
/// with first-order transfer function `m₁ = H/S₀ = 2 sinh² kd / (sinh kd cosh kd + kd)`.
#[derive(Clone, Copy, Debug, Default)]
struct PistonLaw {
    omega: f64,
    a1: f64,
    a2: f64,
    k: f64,
    stroke: f64,
}

impl PistonLaw {
    fn new(height: f64, period: f64, depth: f64, order: u32) -> Self {
        if height <= 0.0 {
            return Self::default();
        }
        let omega = 2.0 * std::f64::consts::PI / period;
        let k = wavenumber(omega, depth);
        let kd = k * depth;
        let (s, c) = (kd.sinh(), kd.cosh());
        let m1 = 2.0 * s * s / (s * c + kd);
        let stroke = height / m1;
        let a1 = 0.5 * stroke;
        let a2 = if order >= 2 {
            height * height / (32.0 * depth) * (3.0 * c / (s * s * s) - 2.0 / m1)
        } else {
            0.0
        };
        Self {
            omega,
            a1,
            a2,
            k,
            stroke,
        }
    }
    fn x(&self, t: f64) -> f64 {
        self.a1 * (self.omega * t).sin() + self.a2 * (2.0 * self.omega * t).sin()
    }
    fn a(&self, t: f64) -> f64 {
        let w = self.omega;
        -w * w * self.a1 * (w * t).sin() - 4.0 * w * w * self.a2 * (2.0 * w * t).sin()
    }
}

// ── Benchmark state ──────────────────────────────────────────────────────────

struct Row {
    t: f64,
    box_x: f64,
    box_z: f64,
    pitch_deg: f64,
    box_vx: f64,
    box_vz: f64,
    box_wy: f64,
    piston_x: f64,
    eta: [f64; 2],
    n_fluid: f64,
    fluid_mass: f64,
    ke_fluid: f64,
    pe_fluid: f64,
    e_body: f64,
    w_piston: f64,
    d_sponge: f64,
    rho_min: f64,
    rho_max: f64,
    rigid_err: f64,
}

struct Bench {
    case_name: String,
    output_csv: Option<String>,
    spacing: f64,
    width_y: f64,
    sample_dt: f64,
    progress_dt: f64,
    next_sample_t: f64,
    next_progress_t: f64,
    max_wall_secs: f64,
    start: Instant,
    step: u64,
    law: PistonLaw,
    piston_x0: f64,
    box_id: u32,
    piston_id: u32,
    box_com0: [f64; 3],
    box_mass: f64,
    sponge_x0: f64,
    sponge_x1: f64,
    sponge_sigma: f64,
    gauges_x: [f64; 2],
    w_piston: f64,
    d_sponge: f64,
    pe_ref: f64,
    rows: Vec<Row>,
    // Two tagged box particles whose separation must stay fixed (rigidity check).
    pair_tags: (u32, u32),
    pair_dist0: f64,
}

impl Default for Bench {
    fn default() -> Self {
        Self {
            case_name: "floating_box".into(),
            output_csv: None,
            spacing: 0.025,
            width_y: 0.1,
            sample_dt: 0.01,
            progress_dt: 0.5,
            next_sample_t: 0.0,
            next_progress_t: 0.5,
            max_wall_secs: 3600.0,
            start: Instant::now(),
            step: 0,
            law: PistonLaw::default(),
            piston_x0: 0.0,
            box_id: 0,
            piston_id: 0,
            box_com0: [0.0; 3],
            box_mass: 0.0,
            sponge_x0: 5.0,
            sponge_x1: 7.0,
            sponge_sigma: 10.0,
            gauges_x: [1.0, 4.6],
            w_piston: 0.0,
            d_sponge: 0.0,
            pe_ref: 0.0,
            rows: Vec::new(),
            pair_tags: (0, 0),
            pair_dist0: 0.0,
        }
    }
}

/// Pitch about +y as the 2-D x–z plane angle (positive rotates +x toward +z),
/// i.e. `−θ_y` for a right-handed rotation `θ_y` about +y. This is the sign
/// convention of a 2-D x–z code such as DualSPHysics (chosen a priori, before
/// any comparison; see README).
fn pitch_deg(q: [f64; 4]) -> f64 {
    let theta_y = 2.0 * q[2].atan2(q[0]);
    -theta_y.to_degrees()
}

// ── Setup ────────────────────────────────────────────────────────────────────

#[allow(clippy::too_many_arguments)]
fn setup_bench(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    config: Res<Config>,
    comm: Res<CommResource>,
    table: Res<SphMaterialTable>,
    mut rbs: ResMut<SphRigidBodies>,
    mut b: ResMut<Bench>,
) {
    b.case_name = cfg_str(&config, "bench", "case").unwrap_or_else(|| "floating_box".into());
    b.output_csv = cfg_str(&config, "bench", "output_csv");
    b.spacing = cfg_f64(&config, "bench", "spacing", 0.025);
    b.width_y = cfg_f64(&config, "bench", "width_y", 4.0 * b.spacing);
    b.sample_dt = cfg_f64(&config, "bench", "sample_dt", 0.01);
    b.progress_dt = cfg_f64(&config, "bench", "progress_dt", 0.5);
    b.max_wall_secs = cfg_f64(&config, "bench", "max_wall_secs", 3600.0);
    b.next_sample_t = b.sample_dt;
    b.next_progress_t = b.progress_dt;
    b.sponge_x0 = cfg_f64(&config, "bench", "sponge_x0", 5.0);
    b.sponge_x1 = cfg_f64(&config, "bench", "sponge_x1", 7.0);
    b.sponge_sigma = cfg_f64(&config, "bench", "sponge_sigma", 10.0);
    b.gauges_x = [
        cfg_f64(&config, "bench", "gauge1_x", 1.0),
        cfg_f64(&config, "bench", "gauge2_x", 4.6),
    ];
    let wave_h = cfg_f64(&config, "bench", "wave_height", 0.10);
    let wave_t = cfg_f64(&config, "bench", "wave_period", 1.2);
    let order = cfg_f64(&config, "bench", "wave_order", 2.0) as u32;
    b.law = PistonLaw::new(wave_h, wave_t, DEPTH, order);
    let piston_face = cfg_f64(&config, "bench", "piston_x", 0.2);

    // Box geometry, relative density and centre of mass (DualSPHysics XML).
    let bmin = [
        cfg_f64(&config, "bench", "box_xmin", 1.85),
        cfg_f64(&config, "bench", "box_zmin", 0.30),
    ];
    let blen = [
        cfg_f64(&config, "bench", "box_lx", 0.30),
        cfg_f64(&config, "bench", "box_lz", 0.20),
    ];
    let rel_density = cfg_f64(&config, "bench", "box_relative_density", 0.5);
    let com_x = cfg_f64(&config, "bench", "box_com_x", 2.0);
    let com_z = cfg_f64(&config, "bench", "box_com_z", 0.405);

    let mut sph = registry.expect_mut::<SphAtom>("setup_bench");
    let n = atoms.nlocal() as usize;

    // Re-initialise every fluid particle to the Tait hydrostatic state measured
    // from the still-water level z = d (the insert blocks below the box would
    // otherwise be referenced to their own region top). A box floating at its
    // equilibrium draft carries exactly this pressure on its keel.
    let mut fluid_params = None;
    for i in 0..n {
        if sph.is_boundary[i] > 0.5 {
            continue;
        }
        if let ConstitutiveModel::Newtonian(fp) = table.model(atoms.atom_type[i] as usize) {
            let depth = (DEPTH - atoms.pos[i][2]).max(0.0);
            let rho = tait_hydrostatic_density(depth, G, fp);
            sph.density[i] = rho;
            sph.pressure[i] = tait_pressure(rho, fp);
            sph.grad_rho[i] = [0.0, 0.0, -rho * G / tait_dp_drho(rho, fp)];
            sph.dev_stress[i] = [0.0; 6];
            fluid_params = Some(*fp);
        }
    }
    let rho0 = fluid_params.map(|f| f.rho_0).unwrap_or(1000.0);

    // Floating box: explicit mass, COM and inertia of a homogeneous box of the
    // periodic width W, with the COM at the DualSPHysics-specified point.
    let w = b.width_y;
    let mass = rel_density * rho0 * blen[0] * blen[1] * w;
    let gc = [bmin[0] + 0.5 * blen[0], bmin[1] + 0.5 * blen[1]];
    let dz = gc[1] - com_z;
    let dxc = gc[0] - com_x;
    let iyy = mass * (blen[0] * blen[0] + blen[1] * blen[1]) / 12.0 + mass * (dxc * dxc + dz * dz);
    let ixx = mass * (w * w + blen[1] * blen[1]) / 12.0 + mass * dz * dz;
    let izz = mass * (blen[0] * blen[0] + w * w) / 12.0 + mass * dxc * dxc;
    let inertia = [ixx, 0.0, 0.0, 0.0, iyy, 0.0, 0.0, 0.0, izz];
    let com = [com_x, 0.5 * w, com_z];
    let body = SphRigidBody::new(0, mass, inertia, com, [0.0; 3], [1.0, 0.0, 0.0, 0.0], [0.0; 3]);
    b.box_id = rbs.add(body);
    b.box_com0 = com;
    b.box_mass = mass;

    // Piston: kinematic rigid body (prescribed motion, fluid force recorded).
    let mut piston_idx = Vec::new();
    let mut box_idx = Vec::new();
    let eps = 1.0e-9;
    for i in 0..n {
        if sph.is_boundary[i] <= 0.5 {
            continue;
        }
        let p = atoms.pos[i];
        if p[0] > bmin[0] - eps
            && p[0] < bmin[0] + blen[0] + eps
            && p[2] > bmin[1] - eps
            && p[2] < bmin[1] + blen[1] + eps
        {
            box_idx.push(i);
        } else if p[0] < piston_face + eps && p[2] > 0.0 {
            piston_idx.push(i);
        }
    }
    let mut piston_body = SphRigidBody::new(
        0,
        1.0,
        [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0],
        [piston_face, 0.5 * w, 0.5],
        [0.0; 3],
        [1.0, 0.0, 0.0, 0.0],
        [0.0; 3],
    );
    piston_body.kinematic = true;
    piston_body.apply_gravity = false;
    b.piston_id = rbs.add(piston_body);
    b.piston_x0 = piston_face;
    rbs.attach_particles(b.box_id, &mut atoms, &mut sph, &box_idx);
    rbs.attach_particles(b.piston_id, &mut atoms, &mut sph, &piston_idx);

    // Rigidity witnesses: the lowest and highest global tags among box
    // particles (opposite corners), reduced over ranks.
    let tmin_local = box_idx
        .iter()
        .map(|&i| atoms.tag[i] as f64)
        .fold(f64::MAX, f64::min);
    let tmax_local = box_idx
        .iter()
        .map(|&i| atoms.tag[i] as f64)
        .fold(f64::MIN, f64::max);
    let gmin = comm.all_reduce_min_f64(tmin_local);
    let gmax = -comm.all_reduce_min_f64(-tmax_local);
    b.pair_tags = (gmin as u32, gmax as u32);
    let pa = find_pos(&atoms, &comm, b.pair_tags.0);
    let pb = find_pos(&atoms, &comm, b.pair_tags.1);
    b.pair_dist0 = dist(pa, pb);

    let n_box = comm.all_reduce_sum_f64(box_idx.len() as f64);
    let n_piston = comm.all_reduce_sum_f64(piston_idx.len() as f64);
    drop(sph);
    let row0 = measure(&atoms, &registry, &comm, &rbs, &b, 0.0);
    b.pe_ref = row0.pe_fluid;
    let mut row0 = row0;
    row0.pe_fluid = 0.0;
    row0.e_body = 0.0;
    if comm.rank() == 0 {
        println!(
            "bench_dualsphysics_floating_box [{}]: ranks={} dx={:.5} W={:.4} n_fluid={} n_box={} n_piston={} dt={:.3e}",
            b.case_name, comm.size(), b.spacing, w, row0.n_fluid, n_box, n_piston, atoms.dt
        );
        println!(
            "  piston: k={:.5} rad/m (L={:.4} m), stroke S0={:.5} m, a1={:.5} a2={:.6} m; box M={:.4} kg Iyy={:.5} kg m^2 COM=({:.3},{:.3})",
            b.law.k,
            if b.law.k > 0.0 { 2.0 * std::f64::consts::PI / b.law.k } else { 0.0 },
            b.law.stroke,
            b.law.a1,
            b.law.a2,
            mass,
            iyy,
            com_x,
            com_z
        );
    }
    b.start = Instant::now();
    b.rows.push(row0);
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// Position of the (unique, local) particle with global `tag`, reduced over ranks.
fn find_pos(atoms: &Atom, comm: &CommResource, tag: u32) -> [f64; 3] {
    let mut p = [0.0; 3];
    for i in 0..atoms.nlocal() as usize {
        if atoms.tag[i] == tag {
            p = atoms.pos[i];
        }
    }
    [
        comm.all_reduce_sum_f64(p[0]),
        comm.all_reduce_sum_f64(p[1]),
        comm.all_reduce_sum_f64(p[2]),
    ]
}

// ── Per-step systems ─────────────────────────────────────────────────────────

/// Prescribe the piston velocity for the step `t_n → t_{n+1}` as the secant
/// `(X(t_{n+1}) − X(t_n)) / Δt`, so the rigid-body drift reproduces `X(t)`
/// exactly at every step, and its acceleration `Ẍ(t_{n+1})` for the Adami
/// moving-wall pressure extrapolation. Runs before `sph_rb_init_integ`.
fn piston_drive(atoms: Res<Atom>, mut rbs: ResMut<SphRigidBodies>, b: Res<Bench>) {
    let dt = atoms.dt;
    let t0 = b.step as f64 * dt;
    let t1 = t0 + dt;
    let x0 = b.law.x(t0);
    let x1 = b.law.x(t1);
    if let Some(p) = rbs.get_mut(b.piston_id) {
        p.vel = [(x1 - x0) / dt, 0.0, 0.0];
        p.omega = [0.0; 3];
        p.acc = [b.law.a(t1), 0.0, 0.0];
        // Remove any accumulated round-off: pin the pre-drift position.
        p.pos[0] = b.piston_x0 + x0;
    }
}

/// Restrict the floating box to surge, heave and pitch (the quasi-2-D flume's
/// in-plane DOF), and accumulate the piston work `W = −∫ F_fluid→piston · V dt`.
/// Runs in `PostForce` after `sph_rb_forces`.
fn planar_constraint(atoms: Res<Atom>, mut rbs: ResMut<SphRigidBodies>, mut b: ResMut<Bench>) {
    let dt = atoms.dt;
    if let Some(body) = rbs.get_mut(b.box_id) {
        body.force[1] = 0.0;
        body.torque[0] = 0.0;
        body.torque[2] = 0.0;
        body.update_accelerations();
    }
    if let Some(p) = rbs.get(b.piston_id) {
        let power = -(p.fluid_force[0] * p.vel[0]);
        b.w_piston += power * dt;
    }
}

/// Velocity damping zone `v ← v · exp(−σ(x) Δt)`, `σ = σ_max ((x − x₀)/(x₁ − x₀))²`,
/// replacing the DualSPHysics sloping beach. Records the removed kinetic energy.
fn sponge(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    comm: Res<CommResource>,
    mut b: ResMut<Bench>,
) {
    let sph = registry.expect::<SphAtom>("sponge");
    let dt = atoms.dt;
    let span = (b.sponge_x1 - b.sponge_x0).max(1.0e-12);
    let mut removed = 0.0;
    for i in 0..atoms.nlocal() as usize {
        if sph.is_boundary[i] > 0.5 {
            continue;
        }
        let x = atoms.pos[i][0];
        if x <= b.sponge_x0 {
            continue;
        }
        let s = ((x - b.sponge_x0) / span).min(1.0);
        let f = (-b.sponge_sigma * s * s * dt).exp();
        let v = atoms.vel[i];
        let v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        removed += 0.5 * sph.particle_mass[i] * v2 * (1.0 - f * f);
        atoms.vel[i] = [v[0] * f, v[1] * f, v[2] * f];
    }
    b.d_sponge += comm.all_reduce_sum_f64(removed);
}

fn measure(
    atoms: &Atom,
    registry: &AtomDataRegistry,
    comm: &CommResource,
    rbs: &SphRigidBodies,
    b: &Bench,
    t: f64,
) -> Row {
    let sph = registry.expect::<SphAtom>("measure");
    let dx = b.spacing;
    let half_w = 1.5 * dx;
    let col_area = 2.0 * half_w * b.width_y;
    let vol0 = dx * dx * dx;
    let mut cnt = [0.0f64; 2];
    let mut nf = 0.0;
    let mut mass = 0.0;
    let mut ke = 0.0;
    let mut pe = 0.0;
    let mut rho_min = f64::MAX;
    let mut rho_max = f64::MIN;
    for i in 0..atoms.nlocal() as usize {
        if sph.is_boundary[i] > 0.5 {
            continue;
        }
        let p = atoms.pos[i];
        let v = atoms.vel[i];
        let m = sph.particle_mass[i];
        nf += 1.0;
        mass += m;
        ke += 0.5 * m * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        pe += m * G * p[2];
        rho_min = rho_min.min(sph.density[i]);
        rho_max = rho_max.max(sph.density[i]);
        for (c, gx) in cnt.iter_mut().zip(b.gauges_x.iter()) {
            if (p[0] - gx).abs() <= half_w {
                *c += vol0;
            }
        }
    }
    let nf = comm.all_reduce_sum_f64(nf);
    let mass = comm.all_reduce_sum_f64(mass);
    let ke = comm.all_reduce_sum_f64(ke);
    let pe = comm.all_reduce_sum_f64(pe) - b.pe_ref;
    let rho_min = comm.all_reduce_min_f64(rho_min);
    let rho_max = -comm.all_reduce_min_f64(-rho_max);
    let eta = [
        comm.all_reduce_sum_f64(cnt[0]) / col_area - DEPTH,
        comm.all_reduce_sum_f64(cnt[1]) / col_area - DEPTH,
    ];
    drop(sph);
    let body = rbs.get(b.box_id).expect("box body");
    let piston_x = rbs.get(b.piston_id).map(|p| p.pos[0]).unwrap_or(0.0) - b.piston_x0;
    let e_body = body.kinetic_energy() + body.mass * G * (body.pos[2] - b.box_com0[2]);
    let pa = find_pos(atoms, comm, b.pair_tags.0);
    let pb = find_pos(atoms, comm, b.pair_tags.1);
    Row {
        t,
        box_x: body.pos[0] - b.box_com0[0],
        box_z: body.pos[2] - b.box_com0[2],
        pitch_deg: pitch_deg(body.quat),
        box_vx: body.vel[0],
        box_vz: body.vel[2],
        box_wy: body.omega[1],
        piston_x,
        eta,
        n_fluid: nf,
        fluid_mass: mass,
        ke_fluid: ke,
        pe_fluid: pe,
        e_body,
        w_piston: b.w_piston,
        d_sponge: b.d_sponge,
        rho_min,
        rho_max,
        rigid_err: (dist(pa, pb) - b.pair_dist0).abs(),
    }
}

fn record(
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    comm: Res<CommResource>,
    rbs: Res<SphRigidBodies>,
    mut b: ResMut<Bench>,
) {
    b.step += 1;
    let t = b.step as f64 * atoms.dt;
    if t + 1.0e-12 < b.next_sample_t {
        return;
    }
    let row = measure(&atoms, &registry, &comm, &rbs, &b, t);
    if t + 1.0e-12 >= b.next_progress_t {
        if comm.rank() == 0 {
            let wall = b.start.elapsed().as_secs_f64();
            println!(
                "  t={:.2}s step={} wall={:.0}s surge={:+.4} heave={:+.4} pitch={:+.2}deg eta1={:+.4} rho=[{:.1},{:.1}] nf={} W={:.3}J D={:.3}J",
                t, b.step, wall, row.box_x, row.box_z, row.pitch_deg, row.eta[0], row.rho_min, row.rho_max,
                row.n_fluid, row.w_piston, row.d_sponge
            );
        }
        while b.next_progress_t <= t + 1.0e-12 {
            b.next_progress_t += b.progress_dt;
        }
    }
    let finite = row.box_x.is_finite() && row.box_z.is_finite() && row.pitch_deg.is_finite();
    b.rows.push(row);
    while b.next_sample_t <= t + 1.0e-12 {
        b.next_sample_t += b.sample_dt;
    }
    let wall = -comm.all_reduce_min_f64(-b.start.elapsed().as_secs_f64());
    if wall >= b.max_wall_secs || !finite {
        if comm.rank() == 0 {
            eprintln!(
                "{}: {} reached at t={:.3}s (step {}, wall {:.0}s); flushing partial CSV",
                if finite { "WALL_CAP" } else { "NONFINITE" },
                b.case_name,
                t,
                b.step,
                wall
            );
            if let Some(ref p) = b.output_csv {
                let _ = write_csv(p, &b);
            }
        }
        std::process::exit(if finite { 2 } else { 1 });
    }
}

fn write_csv(path: &str, b: &Bench) -> std::io::Result<()> {
    let p = Path::new(path);
    if let Some(parent) = p.parent() {
        fs::create_dir_all(parent)?;
    }
    let mut w = BufWriter::new(File::create(p)?);
    writeln!(
        w,
        "t_s,surge_m,heave_m,pitch_deg,vx_ms,vz_ms,wy_rads,piston_x_m,eta1_m,eta2_m,n_fluid,fluid_mass_kg,ke_fluid_J,pe_fluid_J,e_body_J,w_piston_J,d_sponge_J,rho_min,rho_max,rigid_err_m"
    )?;
    for r in &b.rows {
        writeln!(
            w,
            "{:.5},{:.6},{:.6},{:.4},{:.5},{:.5},{:.5},{:.6},{:.5},{:.5},{:.0},{:.10e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.3},{:.3},{:.3e}",
            r.t, r.box_x, r.box_z, r.pitch_deg, r.box_vx, r.box_vz, r.box_wy, r.piston_x,
            r.eta[0], r.eta[1], r.n_fluid, r.fluid_mass, r.ke_fluid, r.pe_fluid, r.e_body,
            r.w_piston, r.d_sponge, r.rho_min, r.rho_max, r.rigid_err
        )?;
    }
    w.flush()
}

fn main() {
    let mut app = App::new();
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin)
        .add_plugins(SphRigidBodyPlugin);
    app.add_resource(Bench::default());
    app.add_setup_system(setup_bench, ScheduleSetupSet::PostSetup);
    app.add_update_system(
        piston_drive.label("fb_piston").before("sph_rb_init_integ"),
        ParticleSimScheduleSet::PostInitialIntegration,
    );
    app.add_update_system(
        planar_constraint.label("fb_planar").after("sph_rb_forces"),
        ParticleSimScheduleSet::PostForce,
    );
    app.add_update_system(sponge.label("fb_sponge"), ParticleSimScheduleSet::PostFinalIntegration);
    app.add_update_system(
        record.label("fb_record").after("fb_sponge"),
        ParticleSimScheduleSet::PostFinalIntegration,
    );

    app.add_cleanup_with_app(move |app| {
        let comm = app.get_resource_ref::<CommResource>().expect("CommResource");
        let b = app.get_resource_ref::<Bench>().expect("Bench");
        if comm.rank() != 0 {
            return;
        }
        if let Some(ref p) = b.output_csv {
            if let Err(e) = write_csv(p, &b) {
                eprintln!("ERROR writing {p}: {e}");
                std::process::exit(1);
            }
            println!("Wrote {} samples to {}", b.rows.len(), p);
        }
        let last = b.rows.last().expect("rows");
        let first = &b.rows[0];
        println!("SUMMARY case={}", b.case_name);
        println!("SUMMARY ranks={}", comm.size());
        println!("SUMMARY t_final_s={:.3}", last.t);
        println!("SUMMARY wall_s={:.1}", b.start.elapsed().as_secs_f64());
        println!(
            "SUMMARY fluid_mass_rel_drift={:.3e} n_fluid0={} n_fluid={}",
            (last.fluid_mass - first.fluid_mass).abs() / first.fluid_mass,
            first.n_fluid,
            last.n_fluid
        );
        let max_rigid = b.rows.iter().map(|r| r.rigid_err).fold(0.0, f64::max);
        println!("SUMMARY max_rigid_err_m={:.3e}", max_rigid);
    });

    app.start();
}
