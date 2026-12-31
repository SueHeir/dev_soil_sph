//! # soil_sph_physics — the per-step SPH pipeline
//!
//! The `dev_soil_sph` physics tier's per-timestep work, riding the SOIL substrate.
//! Unlike DEM's single pairwise-contact pass, SPH needs **two neighbor passes**
//! with a per-particle constitutive update and an explicit intra-step halo
//! exchange (`soil_core::forward_comm_borders`) between them:
//!
//! ```text
//! PreForce: sph_density_velgrad   (gather: dρ/dt, L = ∇v, and interior δ-SPH ∇ρ)
//!         → sph_conduction        (gather: Brookshaw/Cleary harmonic-mean ∇·(κ∇T) using step-start ρⁿ)
//!         → sph_integrate_density (ρ += dρ/dt · dt)
//!         → sph_temperature_update(DT/Dt = P − Γ + (2/3ρ)∇·(κ∇T))
//!         → sph_constitutive_update (p = EOS(ρ); two-branch μ(I) + KT stress; Adami static-wall extrapolation)
//!         → forward_comm_borders   ★ push fresh ρ, p, σ, T, grad_rho_valid to ghosts
//! Force  : sph_momentum           (gather: dv/dt = Σ mⱼ(σᵢ/ρᵢ² + σⱼ/ρⱼ² − Πᵢⱼ I)·∇W + boundary repulsion)
//! PostFinalIntegration: sph_check_velocity (stop on a non-finite velocity; also before a stage's first step)
//! ```
//!
//! ## Discretization notes (SPH primer)
//! - **Difference vs. symmetric forms:** continuity (`dρ/dt`) and velocity
//!   gradient (`L = ∇v`) use the difference form `(v_j − v_i) ⊗ ∇W_ij`, which
//!   vanishes identically for constant fields; momentum uses the symmetric form
//!   `m_j (σ_i/ρ_i² + σ_j/ρ_j²) · ∇W_ij`. Each gather uses the owner's smoothing
//!   length and material model, so setup requires one of each across all particles.
//!   With reciprocal neighbors, equal and opposite internal forces conserve linear
//!   momentum. Shear forces need not be central, so angular momentum is not guaranteed.
//! - **Gather formulation:** uses the **full neighbor list** (`[neighbor] newton = false`):
//!   each owner `i` sums over all its neighbors `j` (local or ghost) using
//!   allocation-free register Neumaier compensated summation and writes only `i`,
//!   eliminating reverse-communication timing conflicts and MPI neighbor-order drift.
//!   The systems assert `!neighbor.newton`.
//! - **Continuity density + positivity floor + interior Marrone δ-SPH:** density
//!   is carried as integrated state (avoiding free-surface kernel-deficiency
//!   underestimates of summation density), strictly floored at `ρ ≥ ρ_min`
//!   ([`SphDiluteGuard`]) so expanding ejecta never cross `ρ ≤ 0`. Interior
//!   particles with well-conditioned Bonet–Lok renormalization matrix
//!   `det(B_i) > 0.75` apply Marrone et al. (2011) δ-SPH density diffusion
//!   (`DELTA_SPH = 0.05`) to suppress acoustic pressure noise without acting
//!   across under-supported free surfaces. In the dilute ballistic regime
//!   (`Kn = λ / h ≥ kn_cutoff` or `ρ ≤ ρ_min`), continuum kinetic theory is
//!   disabled (`T_g = 0`) because its gradient expansion needs `λ < h`; shear
//!   production per unit mass, `∝ η_KT/ρ`, would still grow as `1/Φ` there.
//! - **Non-finite states:** a non-finite density, granular temperature or velocity stops the run
//!   on every rank. The message names the first bad particle of the lowest failing rank, which can
//!   be a neighbor of the faulty one if the fault spread within the step, as a non-finite stress
//!   or pressure does. Positions are not checked: a particle with an infinite position is silently
//!   removed at a non-periodic side, and one with a NaN position can stay unnoticed.
//! - **Boundary treatment:** both static frozen boundaries (`is_boundary == 1.0`)
//!   and driven / 6-DOF moving rigid boundaries (`is_boundary == 2.0`) use Adami
//!   et al. (2012) Eq. (27) generalized hydrostatic extrapolation with boundary
//!   acceleration `a_w`: `p_w = max(0, Σ_f (p_f + ρ_f (g − a_w)·r_wf) W_wf / Σ_f W_wf)`.
//!   Granular walls carry their own deviatoric stress from the μ(I) return map at `p_w`; one with
//!   `wall_friction = μ_w` also limits it to `μ_w` times the normal pressure.
//! - **6-DOF rigid-body coupling:** [`SphRigidBodyPlugin`] integrates arbitrary
//!   3×3-inertia rigid bodies with unit quaternions, couples hydrodynamic/granular
//!   reaction forces and torques from `is_boundary == 2.0` particles, and updates
//!   per-particle positions, velocities, and accelerations for Adami Eq. (27).
//! - **Kernel & timestep:** 3D Wendland C2 kernel (`soil_sph_kernel::Kernel::Dim3`),
//!   explicit symplectic Velocity Verlet (`soil_verlet`) constrained by sound CFL
//!   (`Δt ≤ 0.25 h / c_s`) and body-force (`Δt ≤ 0.25 √(h / |a|)`) limits.
//!   Gravity is added by [`SphGravityPlugin`].

// Index-based loops are intentional for the small fixed-size tensor algebra.
#![allow(clippy::needless_range_loop)]

use grass_app::prelude::*;
use grass_scheduler::prelude::*;

use serde::Deserialize;
use soil_core::{
    forward_comm_borders, Atom, AtomDataRegistry, CommResource, Config, Neighbor,
    ParticleSimScheduleSet, RunConfig, RunState, ScheduleSetupSet,
};

use soil_sph_atom::{SphAtom, SphAtomPlugin, SphMaterialTable};
use soil_sph_constitutive::{
    kt_conductivity, kt_cooling_rate, kt_production_rate, marrone_delta_sph_drho_dt,
    morris_viscous_force, pair_correlation, tait_density_from_pressure, tait_pressure,
    two_branch_stress, update_stress, ConstitutiveModel, MaterialParams,
};
use soil_sph_kernel::Kernel;

pub mod rigid_body;
pub use rigid_body::{
    mat3_invert, mat3_mul, mat3_transpose, mat3_vec, quat_conjugate, quat_from_axis_angle,
    quat_identity, quat_mul, quat_normalize, quat_rotate, quat_to_rot_matrix,
    sph_rigid_body_accumulate_forces, sph_rigid_body_final_integrate,
    sph_rigid_body_initial_integrate, vec3_cross, vec3_dot, SphRigidBodies, SphRigidBody,
    SphRigidBodyPlugin,
};

/// Spatial dimension of the kernel (v0: 3D).
const KERNEL: Kernel = Kernel::Dim3;

// ── Small tensor helpers ─────────────────────────────────────────────────────

/// Reconstruct the full Cauchy stress `σ = −p I + s` (as a `Sym3` `[xx,yy,zz,xy,xz,yz]`)
/// for particle `k` from its stored pressure and deviatoric stress.
#[inline]
fn sigma(sph: &SphAtom, k: usize) -> [f64; 6] {
    let p = sph.pressure[k];
    let s = sph.dev_stress[k];
    [s[0] - p, s[1] - p, s[2] - p, s[3], s[4], s[5]]
}

/// Symmetric-3×3 times vector: `(a · g)` with `a = [xx,yy,zz,xy,xz,yz]`.
#[inline]
fn sym3_mat_vec(a: &[f64; 6], g: &[f64; 3]) -> [f64; 3] {
    [
        a[0] * g[0] + a[3] * g[1] + a[4] * g[2],
        a[3] * g[0] + a[1] * g[1] + a[5] * g[2],
        a[4] * g[0] + a[5] * g[1] + a[2] * g[2],
    ]
}

/// Unit vector along `v`, or `None` for a zero vector.
#[inline]
fn unit(v: &[f64; 3]) -> Option<[f64; 3]> {
    let norm = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    (norm > 0.0).then(|| v.map(|c| c / norm))
}

/// Shear traction `σ·n − (n·σ·n) n` of a symmetric stress on the plane with unit normal `n`.
#[inline]
fn shear_traction(stress: &[f64; 6], n: &[f64; 3]) -> [f64; 3] {
    let t = sym3_mat_vec(stress, n);
    let normal = t[0] * n[0] + t[1] * n[1] + t[2] * n[2];
    std::array::from_fn(|d| t[d] - normal * n[d])
}

/// Add the symmetric stress `t ⊗ n + n ⊗ t`, which changes the shear traction on plane `n` by `t`.
#[inline]
fn add_shear_traction(stress: &mut [f64; 6], t: &[f64; 3], n: &[f64; 3]) {
    stress[0] += 2.0 * t[0] * n[0];
    stress[1] += 2.0 * t[1] * n[1];
    stress[2] += 2.0 * t[2] * n[2];
    stress[3] += t[0] * n[1] + n[0] * t[1];
    stress[4] += t[0] * n[2] + n[0] * t[2];
    stress[5] += t[1] * n[2] + n[1] * t[2];
}

/// Wall velocity gradient with the strain rate doubled and the spin left as measured.
#[inline]
fn no_slip_wall_gradient(l: &[f64; 9]) -> [f64; 9] {
    // A flat wall fills half its kernel with bed; the no-slip image `2 v_w − v_f` fills the
    // other half. Approximate at corners and near the free surface (0.77 of the true strain
    // rate) and about twice too high for a buried plate one parcel thick.
    std::array::from_fn(|k| l[k] + 0.5 * (l[k] + l[(k % 3) * 3 + k / 3]))
}

/// Limit the shear traction on the plane with unit normal `n` to `mu_w` times its normal pressure.
#[inline]
fn cap_shear_traction(stress: &mut [f64; 6], n: &[f64; 3], mu_w: f64) {
    let t = sym3_mat_vec(stress, n);
    let pressure = -(t[0] * n[0] + t[1] * n[1] + t[2] * n[2]);
    let limit = mu_w * pressure.max(0.0);
    let shear = shear_traction(stress, n);
    let magnitude = (shear[0] * shear[0] + shear[1] * shear[1] + shear[2] * shear[2]).sqrt();
    if magnitude > limit {
        let change = shear.map(|c| c * (limit / magnitude - 1.0));
        add_shear_traction(stress, &change, n);
    }
}

/// Neumaier compensated addition (`sum + comp` retains ~106 bits of mantissa),
/// eliminating floating-point neighbor summation-order drift across MPI rank
/// decompositions without heap allocations or sorting.
#[inline]
fn neumaier_add(sum: &mut f64, comp: &mut f64, val: f64) {
    let t = *sum + val;
    if sum.abs() >= val.abs() {
        *comp += (*sum - t) + val;
    } else {
        *comp += (val - t) + *sum;
    }
    *sum = t;
}

/// True for static frozen boundaries (`is_boundary == 1.0`).
#[inline]
fn is_static_boundary(flag: f64) -> bool {
    flag > 0.5 && flag < 1.5
}

/// True for any rigid boundary particle: static frozen (`is_boundary == 1.0`)
/// or driven / 6-DOF moving rigid (`is_boundary == 2.0`). Both use Adami et al.
/// (2012) Eq. (27) hydrostatic pressure/stress extrapolation with `(g − a_w)`.
#[inline]
fn is_rigid_boundary(flag: f64) -> bool {
    flag > 0.5
}

// ── Dilute positivity floor & ballistic Knudsen cutoff ───────────────────────

/// Continuity-density positivity floor and dilute ballistic Knudsen cutoff
/// for the kinetic-theory granular-temperature branch.
///
/// Prevents rapidly expanding ejecta from driving integrated continuity density
/// `ρ <= 0` (which would cause `V_j = m_j / ρ_j`, `σ_i / ρ_i²`, and KT
/// transport terms to diverge) and turns off continuum kinetic theory (`T_g = 0`)
/// once the local hard-sphere mean free path exceeds the smoothing length
/// (`Kn = λ / h >= kn_cutoff`).
#[derive(Clone, Copy, Debug)]
pub struct SphDiluteGuard {
    /// Minimum allowed continuity density as a fraction of the material's
    /// critical density `ρ_c`: `ρ_min = rho_min_frac * ρ_c`.
    /// Must be strictly positive; default `1.0e-2` (`0.01 * ρ_c`).
    pub rho_min_frac: f64,
    /// Dilute ballistic Knudsen-number cutoff `Kn = λ(Φ) / h` above which
    /// continuum kinetic theory is invalid and `T_g` is cut off to `0.0`.
    /// Default `1.0`.
    pub kn_cutoff: f64,
}

impl Default for SphDiluteGuard {
    fn default() -> Self {
        Self {
            rho_min_frac: 1.0e-2,
            kn_cutoff: 1.0,
        }
    }
}

/// Strict positivity floor `ρ_min > 0` for a material's continuity density.
#[inline]
pub fn density_floor(mat: &MaterialParams, guard: &SphDiluteGuard) -> f64 {
    (guard.rho_min_frac * mat.rho_c).max(f64::MIN_POSITIVE)
}

/// Strict positivity floor `ρ_min > 0` for any [`ConstitutiveModel`].
#[inline]
pub fn model_density_floor(model: &ConstitutiveModel, guard: &SphDiluteGuard) -> f64 {
    (guard.rho_min_frac * model.ref_density()).max(f64::MIN_POSITIVE)
}

/// Local hard-sphere granular Knudsen number `Kn = λ(Φ) / h`, where
/// `λ = d / (6 √2 Φ g₀(Φ))` is the 3D smooth-sphere mean free path.
/// Returns `f64::INFINITY` when `ρ <= 0` or `h <= 0`.
#[inline]
pub fn granular_knudsen(rho: f64, h: f64, mat: &MaterialParams) -> f64 {
    if rho <= 0.0 || h <= 0.0 || mat.rho_s <= 0.0 {
        return f64::INFINITY;
    }
    let phi = rho / mat.rho_s;
    let g0 = pair_correlation(phi);
    let denom = 6.0 * std::f64::consts::SQRT_2 * phi * g0 * h;
    if denom <= 0.0 {
        f64::INFINITY
    } else {
        mat.d / denom
    }
}

/// True when a fluid particle is in the dilute ballistic (free-molecular)
/// regime where continuum kinetic theory breaks down: either at/below the
/// density positivity floor (`ρ <= ρ_min`) or `Kn = λ / h >= kn_cutoff`.
#[inline]
pub fn is_dilute_ballistic(
    rho: f64,
    h: f64,
    mat: &MaterialParams,
    guard: &SphDiluteGuard,
) -> bool {
    let rho_min = density_floor(mat, guard);
    rho <= rho_min || granular_knudsen(rho, h, mat) >= guard.kn_cutoff
}

/// Invert a 3×3 row-major matrix when well-conditioned (`det > 0.75`).
/// Used for Bonet–Lok / Randles–Libersky kernel-gradient renormalization
/// `B_i = Σ_j V_j (x_j − x_i) ⊗ ∇W_ij`: true interior particles (`det ≈ 1.0`)
/// receive 1st-order consistent renormalization for Marrone δ-SPH, while free
/// surfaces (`det ≈ 0.50`) and thin advancing toes (`det ≤ 0.35`) return `None`
/// so density diffusion never acts across under-supported free surfaces
/// (Marrone et al. 2011 §2.2).
#[inline]
fn invert_3x3(m: &[f64; 9]) -> Option<[f64; 9]> {
    let c00 = m[4] * m[8] - m[5] * m[7];
    let c01 = m[5] * m[6] - m[3] * m[8];
    let c02 = m[3] * m[7] - m[4] * m[6];
    let det = m[0] * c00 + m[1] * c01 + m[2] * c02;
    if det <= 0.75 {
        return None;
    }
    let inv_det = 1.0 / det;
    Some([
        c00 * inv_det,
        (m[2] * m[7] - m[1] * m[8]) * inv_det,
        (m[1] * m[5] - m[2] * m[4]) * inv_det,
        c01 * inv_det,
        (m[0] * m[8] - m[2] * m[6]) * inv_det,
        (m[2] * m[3] - m[0] * m[5]) * inv_det,
        c02 * inv_det,
        (m[1] * m[6] - m[0] * m[7]) * inv_det,
        (m[0] * m[4] - m[1] * m[3]) * inv_det,
    ])
}

// ── Pass 1: density rate + velocity gradient (PreForce) ──────────────────────

/// Marrone et al. (2011) gradient-consistent δ-SPH density-diffusion coefficient.
/// Uses the renormalized density gradient `⟨∇ρ_eff⟩^L` on interior connected
/// fluid-fluid pairs (where both particles have a well-conditioned `B_i⁻¹`,
/// `det(B_i) > 0.75`) so diffusion vanishes identically for any linear
/// density/pressure field and never degrades to uncompensated Molteni–Colagrossi
/// diffusion at free surfaces or thin advancing granular toes.
const DELTA_SPH: f64 = 0.05;

/// Gather pass: for each owner `i`, accumulate the continuity density rate
/// `dρ/dt_i = Σⱼ mⱼ (vᵢ − vⱼ)·∇Wᵢⱼ` (plus Marrone et al. 2011 gradient-consistent
/// δ-SPH density diffusion on connected fluid-fluid pairs), the velocity gradient
/// `Lᵢ = Σⱼ Vⱼ (vⱼ − vᵢ) ⊗ ∇Wᵢⱼ`, and the Bonet–Lok renormalized effective-density
/// gradient `⟨∇ρ_eff⟩^L_i = Bᵢ⁻ᵀ Σⱼ Vⱼ (ρ_eff,j − ρ_eff,i) ∇Wᵢⱼ`. All accumulators
/// are zeroed by SOIL each step; allocation-free SoA with Neumaier compensated
/// summation for MPI summation-order invariance.
pub fn sph_density_velgrad(
    atoms: Res<Atom>,
    neighbor: Res<Neighbor>,
    registry: Res<AtomDataRegistry>,
    table: Res<SphMaterialTable>,
    guard: Res<SphDiluteGuard>,
) {
    assert!(
        !neighbor.newton,
        "dev_soil_sph uses a gather formulation; set [neighbor] newton = false"
    );
    let mut sph = registry.expect_mut::<SphAtom>("sph_density_velgrad");
    let nlocal = atoms.nlocal() as usize;

    let mut cur_i: Option<usize> = None;
    let mut drho_sum = 0.0f64;
    let mut drho_comp = 0.0f64;
    let mut l_sum = [0.0f64; 9];
    let mut l_comp = [0.0f64; 9];
    let mut b_sum = [0.0f64; 9];
    let mut b_comp = [0.0f64; 9];
    let mut gr_sum = [0.0f64; 3];
    let mut gr_comp = [0.0f64; 3];

    let flush = |sph: &mut SphAtom,
                 idx: usize,
                 drho_sum: f64,
                 drho_comp: f64,
                 l_sum: &[f64; 9],
                 l_comp: &[f64; 9],
                 b_sum: &[f64; 9],
                 b_comp: &[f64; 9],
                 gr_sum: &[f64; 3],
                 gr_comp: &[f64; 3]| {
        sph.drho_dt[idx] += drho_sum + drho_comp;
        let l_raw: [f64; 9] = std::array::from_fn(|k| l_sum[k] + l_comp[k]);
        let b_mat: [f64; 9] = std::array::from_fn(|k| b_sum[k] + b_comp[k]);
        let gr_raw: [f64; 3] = std::array::from_fn(|k| gr_sum[k] + gr_comp[k]);
        for k in 0..9 {
            sph.velgrad[idx][k] += l_raw[k];
        }
        if let Some(b_inv) = invert_3x3(&b_mat) {
            for d in 0..3 {
                sph.grad_rho_next[idx][d] =
                    gr_raw[0] * b_inv[d] + gr_raw[1] * b_inv[3 + d] + gr_raw[2] * b_inv[6 + d];
            }
            sph.grad_rho_valid_next[idx] = 1.0;
        } else {
            sph.grad_rho_next[idx] = [0.0; 3];
            sph.grad_rho_valid_next[idx] = 0.0;
        }
    };

    for (i, j) in neighbor.pairs(nlocal) {
        if cur_i != Some(i) {
            if let Some(prev) = cur_i {
                flush(
                    &mut sph, prev, drho_sum, drho_comp, &l_sum, &l_comp, &b_sum, &b_comp,
                    &gr_sum, &gr_comp,
                );
            }
            cur_i = Some(i);
            drho_sum = 0.0;
            drho_comp = 0.0;
            l_sum = [0.0; 9];
            l_comp = [0.0; 9];
            b_sum = [0.0; 9];
            b_comp = [0.0; 9];
            gr_sum = [0.0; 3];
            gr_comp = [0.0; 3];
        }

        let dx = [
            atoms.pos[i][0] - atoms.pos[j][0],
            atoms.pos[i][1] - atoms.pos[j][1],
            atoms.pos[i][2] - atoms.pos[j][2],
        ];
        let h = sph.h[i];
        let gradw = KERNEL.grad_w(dx, h);
        if gradw == [0.0, 0.0, 0.0] {
            continue;
        }
        let model = table.model(atoms.atom_type[i] as usize);
        let rho_min = model_density_floor(model, &guard);
        let vol_j = sph.particle_mass[j] / sph.density[j].max(rho_min);
        let mj = sph.particle_mass[j];
        // v_j − v_i
        let dvji = [
            atoms.vel[j][0] - atoms.vel[i][0],
            atoms.vel[j][1] - atoms.vel[i][1],
            atoms.vel[j][2] - atoms.vel[i][2],
        ];
        // B_i += vol_j (x_j − x_i) ⊗ ∇W = vol_j (−dx) ⊗ ∇W
        // L_raw += vol_j (v_j − v_i) ⊗ ∇W
        for a in 0..3 {
            for b in 0..3 {
                let k = a * 3 + b;
                neumaier_add(&mut l_sum[k], &mut l_comp[k], vol_j * dvji[a] * gradw[b]);
                neumaier_add(&mut b_sum[k], &mut b_comp[k], -vol_j * dx[a] * gradw[b]);
            }
        }
        // Renormalized effective-density gradient numerator: Σ_j V_j (ρ_eff_j − ρ_eff_i) ∇W
        let (rho_eff_i, rho_eff_j) = match model {
            ConstitutiveModel::Granular(mat) => {
                (sph.density[i].max(mat.rho_c), sph.density[j].max(mat.rho_c))
            }
            ConstitutiveModel::Newtonian(_) => (sph.density[i], sph.density[j]),
        };
        let drho_eff = rho_eff_j - rho_eff_i;
        for b in 0..3 {
            neumaier_add(&mut gr_sum[b], &mut gr_comp[b], vol_j * drho_eff * gradw[b]);
        }

        // dρ/dt_i += m_j (v_i − v_j)·∇W = −m_j (v_j − v_i)·∇W (variationally dual to momentum)
        let dot = dvji[0] * gradw[0] + dvji[1] * gradw[1] + dvji[2] * gradw[2];
        neumaier_add(&mut drho_sum, &mut drho_comp, -mj * dot);

        // Marrone et al. (2011) gradient-consistent δ-SPH density diffusion on
        // interior fluid-fluid pairs (both particles have det(B) > 0.75).
        match model {
            ConstitutiveModel::Granular(mat) => {
                if DELTA_SPH > 0.0
                    && sph.is_boundary[i] <= 0.5
                    && sph.is_boundary[j] <= 0.5
                    && sph.pressure[i] > 0.0
                    && sph.pressure[j] > 0.0
                    && sph.grad_rho_valid[i] > 0.5
                    && sph.grad_rho_valid[j] > 0.5
                {
                    let gi = sph.grad_rho[i];
                    let gj = sph.grad_rho[j];
                    let r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
                    let inv_r2 = 1.0 / (r2 + 0.01 * h * h);
                    let c_s = mat.sound_speed();
                    let coeff = 2.0 * (rho_eff_i - rho_eff_j) * inv_r2;
                    let psi_dot_gw = (coeff * dx[0] - (gi[0] + gj[0])) * gradw[0]
                        + (coeff * dx[1] - (gi[1] + gj[1])) * gradw[1]
                        + (coeff * dx[2] - (gi[2] + gj[2])) * gradw[2];
                    neumaier_add(
                        &mut drho_sum,
                        &mut drho_comp,
                        DELTA_SPH * h * c_s * vol_j * psi_dot_gw,
                    );
                }
            }
            ConstitutiveModel::Newtonian(fluid) => {
                if fluid.delta_sph > 0.0
                    && sph.is_boundary[i] <= 0.5
                    && sph.is_boundary[j] <= 0.5
                    && sph.grad_rho_valid[i] > 0.5
                    && sph.grad_rho_valid[j] > 0.5
                {
                    let diff = marrone_delta_sph_drho_dt(
                        rho_eff_i,
                        rho_eff_j,
                        sph.grad_rho[i],
                        sph.grad_rho[j],
                        dx,
                        gradw,
                        h,
                        vol_j,
                        fluid,
                    );
                    neumaier_add(&mut drho_sum, &mut drho_comp, diff);
                }
            }
        }
    }
    if let Some(prev) = cur_i {
        flush(
            &mut sph, prev, drho_sum, drho_comp, &l_sum, &l_comp, &b_sum, &b_comp, &gr_sum,
            &gr_comp,
        );
    }
}

// ── Density integration (PreForce, after pass 1) ─────────────────────────────

/// Stops every rank with one message if any rank passes a `bad` particle; all ranks must call it.
fn stop_on_nonfinite(comm: &CommResource, atoms: &Atom, bad: Option<usize>, quantity: &str) {
    // Even empty ranks participate. Only the lowest failing rank supplies the diagnostic.
    let rank = comm.rank();
    let candidate = if bad.is_some() { rank } else { comm.size() };
    let owner = comm.0.all_reduce_min_f64(candidate as f64);
    if owner == comm.size() as f64 {
        return;
    }

    // Particle tags are u32, exactly representable in the f64 reduction.
    let (tag, pos) = match bad {
        Some(i) if rank as f64 == owner => (atoms.tag[i], atoms.pos[i]),
        _ => (0, [0.0; 3]),
    };
    let tag = comm.0.all_reduce_sum_f64(f64::from(tag)) as u32;
    let pos = pos.map(|x| comm.0.all_reduce_sum_f64(x));
    panic!("non-finite {quantity}: tag={tag} position={pos:?} rank={owner}");
}

/// Integrate the continuity density for fluid particles:
/// `ρ_i = max(ρ_min, ρ_i + dρ/dt_i · dt)` (strictly positive floor via
/// [`SphDiluteGuard`] so rapidly expanding ejecta never cross `ρ ≤ 0`) and
/// commit the double-buffered `grad_rho`. All rigid boundary particles
/// (`is_boundary == 1.0` static and `is_boundary == 2.0` driven/moving)
/// receive hydrostatic-extrapolated density/pressure in
/// [`sph_boundary_extrapolate`]. A non-finite density stops the run on every rank.
pub fn sph_integrate_density(
    atoms: Res<Atom>,
    comm: Res<CommResource>,
    registry: Res<AtomDataRegistry>,
    table: Res<SphMaterialTable>,
    guard: Res<SphDiluteGuard>,
) {
    let mut sph = registry.expect_mut::<SphAtom>("sph_integrate_density");
    let dt = atoms.dt;
    let mut bad = None;
    for i in 0..atoms.nlocal() as usize {
        sph.grad_rho[i] = sph.grad_rho_next[i];
        sph.grad_rho_valid[i] = sph.grad_rho_valid_next[i];
        if is_rigid_boundary(sph.is_boundary[i]) {
            continue;
        }
        let model = table.model(atoms.atom_type[i] as usize);
        let rho_min = model_density_floor(model, &guard);
        let rho_next = sph.density[i] + sph.drho_dt[i] * dt;
        if !rho_next.is_finite() {
            bad = Some(i);
            break;
        }
        sph.density[i] = rho_next.max(rho_min);
    }
    stop_on_nonfinite(&comm, &atoms, bad, "density");
}

// ── Granular-temperature conduction (PreForce gather, before the T update) ───

/// SPH-Laplacian gather for the conduction term `∇·(κ∇T)` (Cleary/Brookshaw
/// form), accumulated into the `lap_t` column. For each owner `i`:
/// `∇·(κ∇T)_i = Σⱼ (mⱼ/ρⱼ)(κᵢ+κⱼ)(Tᵢ−Tⱼ)(rᵢⱼ·∇Wᵢⱼ)/(‖rᵢⱼ‖²+εh²)`.
/// Reduces to `κ∇²T` for uniform κ; the sign diffuses heat hot→cold. κ uses the
/// owner's material (base `atom_type` isn't forwarded — single-material v0).
pub fn sph_conduction(
    atoms: Res<Atom>,
    neighbor: Res<Neighbor>,
    registry: Res<AtomDataRegistry>,
    table: Res<SphMaterialTable>,
    guard: Res<SphDiluteGuard>,
) {
    let mut sph = registry.expect_mut::<SphAtom>("sph_conduction");
    let nlocal = atoms.nlocal() as usize;
    let mut cur_i: Option<usize> = None;
    let mut lap_sum = 0.0f64;
    let mut lap_comp = 0.0f64;

    for (i, j) in neighbor.pairs(nlocal) {
        if cur_i != Some(i) {
            if let Some(prev) = cur_i {
                sph.lap_t[prev] += lap_sum + lap_comp;
            }
            cur_i = Some(i);
            lap_sum = 0.0;
            lap_comp = 0.0;
        }
        if is_rigid_boundary(sph.is_boundary[i]) || is_rigid_boundary(sph.is_boundary[j]) {
            continue;
        }
        let ti = sph.temperature[i];
        let tj = sph.temperature[j];
        // No flux if both cold (κ = 0 there) — cheap skip.
        if ti <= 0.0 && tj <= 0.0 {
            continue;
        }
        let mat = match table.model(atoms.atom_type[i] as usize) {
            ConstitutiveModel::Granular(m) => m,
            ConstitutiveModel::Newtonian(_) => continue,
        };
        let h = sph.h[i];
        // Continuum conduction is invalid in the dilute ballistic regime.
        if is_dilute_ballistic(sph.density[i], h, mat, &guard)
            || is_dilute_ballistic(sph.density[j], sph.h[j], mat, &guard)
        {
            continue;
        }
        let dx = [
            atoms.pos[i][0] - atoms.pos[j][0],
            atoms.pos[i][1] - atoms.pos[j][1],
            atoms.pos[i][2] - atoms.pos[j][2],
        ];
        let gradw = KERNEL.grad_w(dx, h);
        if gradw == [0.0, 0.0, 0.0] {
            continue;
        }
        let ki = kt_conductivity(sph.density[i], ti, mat);
        let kj = kt_conductivity(sph.density[j], tj, mat);
        let r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
        let rdotgw = dx[0] * gradw[0] + dx[1] * gradw[1] + dx[2] * gradw[2];
        let rho_min = density_floor(mat, &guard);
        let vol_j = sph.particle_mass[j] / sph.density[j].max(rho_min);
        neumaier_add(
            &mut lap_sum,
            &mut lap_comp,
            vol_j * (ki + kj) * (ti - tj) * rdotgw / (r2 + 0.01 * h * h),
        );
    }
    if let Some(prev) = cur_i {
        sph.lap_t[prev] += lap_sum + lap_comp;
    }
}

// ── Granular-temperature update (PreForce, after density integration) ────────

/// Evolve the granular temperature `T` via `DT/Dt = P − Γ + (2/3ρ)∇·(κ∇T)`
/// (collisional shear production, inelastic Haff cooling, and Brookshaw/Cleary
/// harmonic-mean conduction). Per-particle; clamps `T ≥ 0` and cuts off
/// `T = 0` in the dilute ballistic Knudsen regime ([`is_dilute_ballistic`])
/// where continuum kinetic theory breaks down. A non-finite `T` stops the run on every rank.
pub fn sph_temperature_update(
    atoms: Res<Atom>,
    comm: Res<CommResource>,
    registry: Res<AtomDataRegistry>,
    table: Res<SphMaterialTable>,
    guard: Res<SphDiluteGuard>,
) {
    let mut sph = registry.expect_mut::<SphAtom>("sph_temperature_update");
    let dt = atoms.dt;
    let mut bad = None;
    for i in 0..atoms.nlocal() as usize {
        if is_rigid_boundary(sph.is_boundary[i]) {
            continue;
        }
        let mat = match table.model(atoms.atom_type[i] as usize) {
            ConstitutiveModel::Granular(m) => m,
            ConstitutiveModel::Newtonian(_) => continue,
        };
        let rho = sph.density[i];
        if is_dilute_ballistic(rho, sph.h[i], mat, &guard) {
            sph.temperature[i] = 0.0;
            continue;
        }
        let t = sph.temperature[i];
        let l = sph.velgrad[i];
        // dT/dt = production (shear heating) − dissipation + (2/3ρ)∇·(κ∇T).
        let conduction = (2.0 / (3.0 * rho)) * sph.lap_t[i];
        let dt_dt = kt_production_rate(rho, t, &l, mat) + kt_cooling_rate(rho, t, mat) + conduction;
        let t_next = t + dt_dt * dt;
        if !t_next.is_finite() {
            bad = Some(i);
            break;
        }
        sph.temperature[i] = t_next.max(0.0);
    }
    stop_on_nonfinite(&comm, &atoms, bad, "granular temperature");
}

// ── Constitutive update (PreForce, after integration) ────────────────────────

/// Per-particle stress update for fluid particles: `p = EOS(ρ)` and the μ(I)
/// return map evolving the deviatoric stress. Rigid boundary particles (both
/// static `is_boundary == 1.0` and driven/moving `is_boundary == 2.0`) are
/// updated afterwards in [`sph_boundary_extrapolate`] using Adami hydrostatic
/// pressure extrapolation from neighboring fluid particles.
pub fn sph_constitutive_update(
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    table: Res<SphMaterialTable>,
) {
    let mut sph = registry.expect_mut::<SphAtom>("sph_constitutive_update");
    let dt = atoms.dt;
    for i in 0..atoms.nlocal() as usize {
        if is_rigid_boundary(sph.is_boundary[i]) {
            continue;
        }
        match table.model(atoms.atom_type[i] as usize) {
            ConstitutiveModel::Granular(mat) => {
                let s_n = sph.dev_stress_elastic[i];
                let l = sph.velgrad[i];
                let rho = sph.density[i];
                let t = sph.temperature[i];
                let out = two_branch_stress(&s_n, &l, rho, t, dt, mat);
                sph.pressure[i] = out.pressure; // total: p_contact + p_KT
                sph.dev_stress[i] = out.dev_total; // total: s_contact + 2η_KT D' (for force)
                sph.dev_stress_elastic[i] = out.dev_elastic; // persistent s_contact (next s_n)
            }
            ConstitutiveModel::Newtonian(fluid) => {
                sph.pressure[i] = tait_pressure(sph.density[i], fluid);
                sph.dev_stress[i] = [0.0; 6];
                sph.dev_stress_elastic[i] = [0.0; 6];
            }
        }
    }
}

/// Adami et al. (2012) Eq. (27) generalized wall boundary condition for both
/// static frozen boundaries (`is_boundary == 1.0`) and driven / 6-DOF moving
/// rigid boundaries (`is_boundary == 2.0`): extrapolate pressure from
/// neighboring fluid particles with the hydrostatic + wall-acceleration
/// correction
/// `p_w = max(0, [Σ_f (p_f + ρ_f (g − a_w)·(x_w − x_f)) W_wf] / Σ_f W_wf)`,
/// invert the EOS for `ρ_w`, and evolve the whole deviatoric stress of a granular wall with
/// the μ(I) return map at `p_w` from its own no-slip velocity gradient. Copying part of that
/// stress from the bed while the rest is the wall's own feeds energy into a bed at rest.
/// Allocation-free SoA gather over `neighbor.pairs(nlocal)`.
pub fn sph_boundary_extrapolate(
    atoms: Res<Atom>,
    neighbor: Res<Neighbor>,
    registry: Res<AtomDataRegistry>,
    table: Res<SphMaterialTable>,
    gravity: Res<SphGravity>,
) {
    let mut sph = registry.expect_mut::<SphAtom>("sph_boundary_extrapolate");
    let nlocal = atoms.nlocal() as usize;
    let g = gravity.g;

    let mut cur_i: Option<usize> = None;
    let mut w_sum = 0.0f64;
    let mut w_comp = 0.0f64;
    let mut p_sum = 0.0f64;
    let mut p_comp = 0.0f64;
    let mut v_sum = [0.0f64; 3];
    let mut v_comp = [0.0f64; 3];
    let mut n_sum = [0.0f64; 3];
    let mut n_comp = [0.0f64; 3];

    for (i, j) in neighbor.pairs(nlocal) {
        if !is_rigid_boundary(sph.is_boundary[i]) || is_rigid_boundary(sph.is_boundary[j]) {
            continue;
        }
        if cur_i != Some(i) {
            if let Some(prev) = cur_i {
                sph.bnd_w_sum[prev] += w_sum + w_comp;
                sph.bnd_p_num[prev] += p_sum + p_comp;
                for d in 0..3 {
                    sph.bnd_v_num[prev][d] += v_sum[d] + v_comp[d];
                    sph.bnd_n_num[prev][d] += n_sum[d] + n_comp[d];
                }
            }
            cur_i = Some(i);
            w_sum = 0.0;
            w_comp = 0.0;
            p_sum = 0.0;
            p_comp = 0.0;
            v_sum = [0.0; 3];
            v_comp = [0.0; 3];
            n_sum = [0.0; 3];
            n_comp = [0.0; 3];
        }
        let dx = [
            atoms.pos[i][0] - atoms.pos[j][0],
            atoms.pos[i][1] - atoms.pos[j][1],
            atoms.pos[i][2] - atoms.pos[j][2],
        ];
        let r = (dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]).sqrt();
        let w = KERNEL.w(r, sph.h[i]);
        if w == 0.0 {
            continue;
        }
        let a_w = sph.boundary_acc[i];
        let g_eff = [g[0] - a_w[0], g[1] - a_w[1], g[2] - a_w[2]];
        let geff_dot_r = g_eff[0] * dx[0] + g_eff[1] * dx[1] + g_eff[2] * dx[2];
        neumaier_add(&mut w_sum, &mut w_comp, w);
        neumaier_add(
            &mut p_sum,
            &mut p_comp,
            (sph.pressure[j] + sph.density[j] * geff_dot_r) * w,
        );
        let vj = atoms.vel[j];
        let gradw = KERNEL.grad_w(dx, sph.h[i]);
        for d in 0..3 {
            neumaier_add(&mut v_sum[d], &mut v_comp[d], vj[d] * w);
            neumaier_add(&mut n_sum[d], &mut n_comp[d], gradw[d]);
        }
    }
    if let Some(prev) = cur_i {
        sph.bnd_w_sum[prev] += w_sum + w_comp;
        sph.bnd_p_num[prev] += p_sum + p_comp;
        for d in 0..3 {
            sph.bnd_v_num[prev][d] += v_sum[d] + v_comp[d];
            sph.bnd_n_num[prev][d] += n_sum[d] + n_comp[d];
        }
    }

    for i in 0..nlocal {
        if !is_rigid_boundary(sph.is_boundary[i]) {
            continue;
        }
        let w_sum = sph.bnd_w_sum[i];
        match table.model(atoms.atom_type[i] as usize) {
            ConstitutiveModel::Granular(mat) => {
                if w_sum > 0.0 {
                    let p_w = (sph.bnd_p_num[i] / w_sum).max(0.0);
                    let rho_w = mat.rho_c * (1.0 + p_w / mat.k_bulk);
                    sph.density[i] = rho_w;
                    sph.pressure[i] = p_w;
                    let l_w = no_slip_wall_gradient(&sph.velgrad[i]);
                    let s_n = sph.dev_stress_elastic[i];
                    let s_w = update_stress(&s_n, &l_w, rho_w, atoms.dt, mat).dev_stress;
                    sph.dev_stress[i] = s_w;
                    sph.dev_stress_elastic[i] = s_w;
                } else {
                    sph.density[i] = mat.rho_c;
                    sph.pressure[i] = 0.0;
                    sph.dev_stress[i] = [0.0; 6];
                    sph.dev_stress_elastic[i] = [0.0; 6];
                }
                sph.wall_normal[i] = if sph.wall_friction[i] > 0.0 {
                    unit(&sph.bnd_n_num[i]).unwrap_or([0.0; 3])
                } else {
                    [0.0; 3]
                };
                sph.bnd_visc_vel[i] = sph.boundary_vel[i];
            }
            ConstitutiveModel::Newtonian(fluid) => {
                if w_sum > 0.0 {
                    let inv_w = 1.0 / w_sum;
                    let p_raw = sph.bnd_p_num[i] * inv_w;
                    let p_w = if fluid.clamp_negative_pressure {
                        p_raw.max(0.0)
                    } else {
                        p_raw
                    };
                    sph.pressure[i] = p_w;
                    sph.density[i] = tait_density_from_pressure(p_w, fluid);
                    sph.dev_stress[i] = [0.0; 6];
                    // Adami et al. (2012) Eq. (22) no-slip dummy velocity:
                    // ṽ_w = 2 v_w − ⟨v_f⟩.
                    let bw = sph.boundary_vel[i];
                    for d in 0..3 {
                        sph.bnd_visc_vel[i][d] = 2.0 * bw[d] - sph.bnd_v_num[i][d] * inv_w;
                    }
                } else {
                    sph.density[i] = fluid.rho_0;
                    sph.pressure[i] = tait_pressure(fluid.rho_0, fluid);
                    sph.dev_stress[i] = [0.0; 6];
                    sph.bnd_visc_vel[i] = sph.boundary_vel[i];
                }
                sph.dev_stress_elastic[i] = [0.0; 6];
            }
        }
    }
}

// ── Pass 2: momentum (Force) ─────────────────────────────────────────────────

/// Monaghan artificial-viscosity coefficients (linear, quadratic). Provides
/// small numerical shock/acoustic damping alongside interior Marrone δ-SPH
/// (`DELTA_SPH = 0.05`) while letting physical μ(I) friction govern the
/// dissipation.
const AV_ALPHA: f64 = 0.08;
const AV_BETA: f64 = 0.60;

/// Gather pass: stress-divergence force plus Monaghan artificial viscosity.
/// For each owner `i`,
/// `force_i += Σⱼ mᵢ mⱼ (σᵢ/ρᵢ² + σⱼ/ρⱼ² − Πᵢⱼ I)·∇Wᵢⱼ`. Gravity is added separately.
pub fn sph_momentum(
    mut atoms: ResMut<Atom>,
    neighbor: Res<Neighbor>,
    registry: Res<AtomDataRegistry>,
    table: Res<SphMaterialTable>,
) {
    let sph = registry.expect::<SphAtom>("sph_momentum");
    let nlocal = atoms.nlocal() as usize;

    let mut cur_i: Option<usize> = None;
    let mut f_sum = [0.0f64; 3];
    let mut f_comp = [0.0f64; 3];

    for (i, j) in neighbor.pairs(nlocal) {
        if cur_i != Some(i) {
            if let Some(prev) = cur_i {
                for d in 0..3 {
                    atoms.force[prev][d] += f_sum[d] + f_comp[d];
                }
            }
            cur_i = Some(i);
            f_sum = [0.0; 3];
            f_comp = [0.0; 3];
        }
        let dx = [
            atoms.pos[i][0] - atoms.pos[j][0],
            atoms.pos[i][1] - atoms.pos[j][1],
            atoms.pos[i][2] - atoms.pos[j][2],
        ];
        let h = sph.h[i];
        let gradw = KERNEL.grad_w(dx, h);
        if gradw == [0.0, 0.0, 0.0] {
            continue;
        }
        let mi = sph.particle_mass[i];
        let mj = sph.particle_mass[j];
        let rho_i = sph.density[i];
        let rho_j = sph.density[j];
        let rhoi2 = rho_i * rho_i;
        let rhoj2 = rho_j * rho_j;
        let mut sig_i = sigma(&sph, i);
        let mut sig_j = sigma(&sph, j);
        let i_fluid = !is_rigid_boundary(sph.is_boundary[i]);
        let j_fluid = !is_rigid_boundary(sph.is_boundary[j]);
        // The pair force averages both stresses, so a smooth wall must limit both.
        if i_fluid != j_fluid {
            let wall = if i_fluid { j } else { i };
            let (mu_w, n) = (sph.wall_friction[wall], sph.wall_normal[wall]);
            if mu_w > 0.0 && n != [0.0; 3] {
                cap_shear_traction(&mut sig_i, &n, mu_w);
                cap_shear_traction(&mut sig_j, &n, mu_w);
            }
        }
        let mut term: [f64; 6] = std::array::from_fn(|k| sig_i[k] / rhoi2 + sig_j[k] / rhoj2);

        let model = table.model(atoms.atom_type[i] as usize);

        match model {
            ConstitutiveModel::Granular(mat) => {
                // Monaghan artificial viscosity Π_ij: active only for approaching pairs
                // (v_ij·r_ij < 0). Adds an isotropic dissipative pressure (−Π onto the
                // stress-tensor diagonal, since σ = −p I + s here uses compression-positive p).
                let vij = [
                    atoms.vel[i][0] - atoms.vel[j][0],
                    atoms.vel[i][1] - atoms.vel[j][1],
                    atoms.vel[i][2] - atoms.vel[j][2],
                ];
                let i_static_bnd = is_static_boundary(sph.is_boundary[i]);
                let j_static_bnd = is_static_boundary(sph.is_boundary[j]);
                let vdotr = vij[0] * dx[0] + vij[1] * dx[1] + vij[2] * dx[2];
                if vdotr < 0.0 {
                    let r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
                    let mu = h * vdotr / (r2 + 0.01 * h * h);
                    let c_bar = mat.sound_speed();
                    let rho_bar = 0.5 * (rho_i + rho_j);
                    let pi_ij = (-AV_ALPHA * c_bar * mu + AV_BETA * mu * mu) / rho_bar;
                    term[0] -= pi_ij;
                    term[1] -= pi_ij;
                    term[2] -= pi_ij;
                }

                let tg = sym3_mat_vec(&term, &gradw);
                for d in 0..3 {
                    neumaier_add(&mut f_sum[d], &mut f_comp[d], mi * mj * tg[d]);
                }

                // Short-range repulsion (r < 0.769 h ≈ Δ) keeps fluid out of static walls.
                if (i_static_bnd && j_fluid) || (j_static_bnd && i_fluid) {
                    let r = (dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]).sqrt();
                    let r0 = 0.769 * h;
                    if r > 0.0 && r < r0 {
                        let c_s = mat.sound_speed();
                        let m_fluid = if i_static_bnd { mj } else { mi };
                        let f = m_fluid * 0.1 * (c_s * c_s / h) * (1.0 - r / r0);
                        let inv_r = 1.0 / r;
                        for d in 0..3 {
                            neumaier_add(&mut f_sum[d], &mut f_comp[d], f * (dx[d] * inv_r));
                        }
                    }
                }
            }
            ConstitutiveModel::Newtonian(fluid) => {
                // Symmetric pressure-gradient force:
                // F_ij^p = −m_i m_j (p_i/ρ_i² + p_j/ρ_j²) ∇W_ij (via σ = −p I).
                let tg = sym3_mat_vec(&term, &gradw);
                for d in 0..3 {
                    neumaier_add(&mut f_sum[d], &mut f_comp[d], mi * mj * tg[d]);
                }

                // Morris, Fox & Zhu (1997) laminar viscous force.
                if fluid.mu > 0.0 {
                    let apply_visc = (i_fluid && j_fluid)
                        || (fluid.no_slip_walls && (i_fluid != j_fluid));
                    if apply_visc {
                        let vi = if i_fluid {
                            atoms.vel[i]
                        } else {
                            sph.bnd_visc_vel[i]
                        };
                        let vj = if j_fluid {
                            atoms.vel[j]
                        } else {
                            sph.bnd_visc_vel[j]
                        };
                        let vij = [vi[0] - vj[0], vi[1] - vj[1], vi[2] - vj[2]];
                        let fv = morris_viscous_force(
                            mi, mj, rho_i, rho_j, fluid.mu, fluid.mu, dx, vij, gradw, h,
                        );
                        for d in 0..3 {
                            neumaier_add(&mut f_sum[d], &mut f_comp[d], fv[d]);
                        }
                    }
                }
            }
        }
    }
    if let Some(prev) = cur_i {
        for d in 0..3 {
            atoms.force[prev][d] += f_sum[d] + f_comp[d];
        }
    }
}

// ── Plugin ───────────────────────────────────────────────────────────────────

// ── Gravity (body force) ─────────────────────────────────────────────────────

#[derive(Deserialize, Clone, Default)]
#[serde(deny_unknown_fields)]
struct GravityConfig {
    #[serde(default)]
    gx: f64,
    #[serde(default)]
    gy: f64,
    #[serde(default)]
    gz: f64,
}

/// The gravity acceleration vector resource.
pub struct SphGravity {
    pub g: [f64; 3],
}

/// Adds the gravity body force `m·g` to each particle, at the Force phase.
pub fn sph_gravity(
    mut atoms: ResMut<Atom>,
    gravity: Res<SphGravity>,
    registry: Res<AtomDataRegistry>,
) {
    let sph = registry.expect::<SphAtom>("sph_gravity");
    let g = gravity.g;
    for i in 0..atoms.nlocal() as usize {
        // Skip boundary particles (floor/footpad are rigid; their weight is held
        // by the structure, not the bed) so the plate reaction is pure bed force.
        if sph.is_boundary[i] > 0.5 {
            continue;
        }
        let m = sph.particle_mass[i];
        atoms.force[i][0] += m * g[0];
        atoms.force[i][1] += m * g[1];
        atoms.force[i][2] += m * g[2];
    }
}

/// Registers the gravity body force from `[gravity]` (gx, gy, gz).
pub struct SphGravityPlugin;

impl Plugin for SphGravityPlugin {
    fn default_config(&self) -> Option<&str> {
        Some("[gravity]\ngx = 0.0\ngy = 0.0\ngz = -9.81")
    }

    fn build(&self, app: &mut App) {
        let cfg = Config::load::<GravityConfig>(app, "gravity");
        app.add_resource(SphGravity {
            g: [cfg.gx, cfg.gy, cfg.gz],
        });
        app.add_update_system(sph_gravity.label("sph_gravity"), ParticleSimScheduleSet::Force);
    }
}

// ── Boundary freeze ──────────────────────────────────────────────────────────

/// Net reaction of the bed on the **driven** rigid boundary (footpad), plus its
/// mean height — updated each step by [`sph_freeze_boundary`]. `force` is the
/// SPH bed force (gravity excluded); `z` is the footpad's mean height (sinkage =
/// initial − current).
#[derive(Default, Clone, Copy)]
pub struct SphPlateForce {
    pub force: [f64; 3],
    pub z: f64,
    pub n: usize,
}

/// Freeze boundary particles: pin each to its prescribed velocity (`boundary_vel`
/// — `[0,0,0]` static floor/wall, or a driven footpad velocity) and zero its
/// force, so it moves rigidly while still participating in the SPH sums. For the
/// **driven** set, first accumulate the net bed reaction (the force the bed exerts
/// before it is zeroed) into [`SphPlateForce`]. Runs at PostForce, after all force
/// contributions. No-op when there are no boundary particles.
pub fn sph_freeze_boundary(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    mut plate: ResMut<SphPlateForce>,
) {
    let sph = registry.expect::<SphAtom>("sph_freeze_boundary");
    let mut fsum = [0.0f64; 3];
    let mut zsum = 0.0f64;
    let mut npl = 0usize;
    for i in 0..atoms.nlocal() as usize {
        if sph.is_boundary[i] <= 0.5 {
            continue;
        }
        let bv = sph.boundary_vel[i];
        let driven = bv[0] != 0.0 || bv[1] != 0.0 || bv[2] != 0.0;
        if driven && sph.rigid_body_id[i] <= 0.5 {
            // Reaction = bed force on the footpad this step (before zeroing).
            for d in 0..3 {
                fsum[d] += atoms.force[i][d];
            }
            zsum += atoms.pos[i][2];
            npl += 1;
        }
        atoms.force[i] = [0.0; 3];
        atoms.vel[i] = bv; // pin to prescribed velocity (static or driven)
    }
    if npl > 0 {
        *plate = SphPlateForce { force: fsum, z: zsum / npl as f64, n: npl };
    }
}

/// Stops the run on every rank if any particle has a non-finite velocity.
pub fn sph_check_velocity(atoms: Res<Atom>, comm: Res<CommResource>) {
    let mut local = atoms.vel[..atoms.nlocal() as usize].iter();
    let bad = local.position(|v| !v.iter().all(|x| x.is_finite()));
    stop_on_nonfinite(&comm, &atoms, bad, "velocity");
}

/// Require the same kernel length and material on both sides of every SPH pair.
fn sph_check_pair_setup(atoms: Res<Atom>, registry: Res<AtomDataRegistry>, comm: Res<CommResource>) {
    let sph = registry.expect::<SphAtom>("sph_check_pair_setup");
    let n = atoms.nlocal() as usize;

    // Choose a reference from the first owned particle on each nonempty rank.
    // Empty ranks supply no candidate but must take part in both reductions.
    let local_h = &sph.h[..n];
    let h = comm
        .0
        .all_reduce_min_f64(local_h.first().copied().unwrap_or(f64::INFINITY));
    let mixed_h = local_h.iter().any(|&value| value != h);
    assert!(
        comm.0.all_reduce_sum_f64(f64::from(mixed_h)) == 0.0,
        "SPH setup: mixed smoothing lengths are unsupported; use one h"
    );

    let types = &atoms.atom_type[..n];
    let material = comm
        .0
        .all_reduce_min_f64(types.first().map_or(f64::INFINITY, |&id| id as f64));
    let mixed_material = types.iter().any(|&id| id as f64 != material);
    assert!(
        comm.0.all_reduce_sum_f64(f64::from(mixed_material)) == 0.0,
        "SPH setup: mixed material models are unsupported"
    );
}

/// Copy the active stage's `[[run]] dt` into `Atom::dt` (the Verlet integrator reads `Atom::dt`,
/// which otherwise defaults to 1.0 — a catastrophic CFL violation). Mirrors dev_soil_peri's
/// `set_timestep` / DIRT's `calculate_delta_time`.
fn sph_set_timestep(
    mut atoms: ResMut<Atom>,
    run_config: Res<RunConfig>,
    scheduler_manager: Res<SchedulerManager>,
) {
    let dt = run_config.current_stage(scheduler_manager.index).dt;
    if dt > 0.0 {
        atoms.dt = dt;
    }
}

/// Registers the dev_soil_sph per-step SPH systems in their schedule phases.
pub struct SphPhysicsPlugin;

impl Plugin for SphPhysicsPlugin {
    fn dependencies(&self) -> Vec<std::any::TypeId> {
        grass_app::type_ids![SphAtomPlugin]
    }

    fn provides(&self) -> Vec<&str> {
        vec!["sph_forces"]
    }

    fn requires(&self) -> Vec<&str> {
        vec!["sph_particles", "neighbor_list"]
    }

    fn build(&self, app: &mut App) {
        app.add_setup_system(sph_check_pair_setup, ScheduleSetupSet::PostSetup);
        app.add_setup_system(sph_set_timestep, ScheduleSetupSet::PostSetup);
        app.add_resource(SphPlateForce::default());
        if app.get_resource_ref::<SphGravity>().is_none() {
            app.add_resource(SphGravity { g: [0.0; 3] });
        }
        if app.get_resource_ref::<SphDiluteGuard>().is_none() {
            app.add_resource(SphDiluteGuard::default());
        }
        app.add_update_system(
            sph_density_velgrad.label("sph_density"),
            ParticleSimScheduleSet::PreForce,
        )
        // Run conduction before density integration so local and ghost
        // neighbors read the same step-start density ρ^n across MPI ranks.
        .add_update_system(
            sph_conduction.label("sph_conduction").after("sph_density"),
            ParticleSimScheduleSet::PreForce,
        )
        .add_update_system(
            sph_integrate_density
                .label("sph_integ_rho")
                .after("sph_conduction"),
            ParticleSimScheduleSet::PreForce,
        )
        .add_update_system(
            sph_temperature_update.label("sph_temp").after("sph_integ_rho"),
            ParticleSimScheduleSet::PreForce,
        )
        .add_update_system(
            sph_constitutive_update.label("sph_const").after("sph_temp"),
            ParticleSimScheduleSet::PreForce,
        )
        // ★ mid-step halo: push freshly-computed fluid ρ, p, σ to ghosts before
        // boundary extrapolation and momentum read them.
        .add_update_system(
            forward_comm_borders.label("sph_halo").after("sph_const"),
            ParticleSimScheduleSet::PreForce,
        )
        .add_update_system(
            sph_boundary_extrapolate
                .label("sph_bnd_extrap")
                .after("sph_halo"),
            ParticleSimScheduleSet::PreForce,
        )
        .add_update_system(
            forward_comm_borders
                .label("sph_halo_bnd")
                .after("sph_bnd_extrap"),
            ParticleSimScheduleSet::PreForce,
        )
        .add_update_system(
            sph_momentum.label("sph_force"),
            ParticleSimScheduleSet::Force,
        )
        .add_update_system(
            sph_freeze_boundary.label("sph_freeze"),
            ParticleSimScheduleSet::PostForce,
        )
        // At the end of each step, before a rebuild can separate the particle from its neighbors
        // and before a checkpoint can keep the bad state.
        .add_update_system(
            sph_check_velocity
                .before(soil_print::write_restart)
                .before(soil_print::check_stage_end_save),
            ParticleSimScheduleSet::PostFinalIntegration,
        )
        // Velocities from the set-up of a stage, before they move a particle out of the domain.
        .add_update_system(
            sph_check_velocity.run_if(|run: Res<RunState>| run.cycle_count.last() == Some(&0)),
            ParticleSimScheduleSet::PreInitialIntegration,
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sym3_mat_vec_matches_dense() {
        // a = [[1,4,5],[4,2,6],[5,6,3]], g = [1,1,1] → row sums [10,12,14]
        let a = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
        let g = [1.0, 1.0, 1.0];
        assert_eq!(sym3_mat_vec(&a, &g), [10.0, 12.0, 14.0]);
    }

    #[test]
    fn sigma_reconstructs_minus_p_i_plus_s() {
        let mut sph = SphAtom::new();
        sph.pressure.push(10.0);
        sph.dev_stress.push([1.0, 2.0, 3.0, 0.5, 0.6, 0.7]);
        // σ_xx = s_xx − p = 1 − 10 = −9; off-diagonals unchanged
        assert_eq!(sigma(&sph, 0), [-9.0, -8.0, -7.0, 0.5, 0.6, 0.7]);
    }

    #[test]
    fn cap_shear_traction_limits_only_the_shear_on_the_plane() {
        let n = unit(&[0.0, 3.0, 4.0]).unwrap();
        let before = [-120.0, -90.0, -110.0, 30.0, 40.0, -5.0];
        let traction = |s: &[f64; 6]| {
            let t = sym3_mat_vec(s, &n);
            let shear = shear_traction(s, &n);
            let magnitude = shear.iter().map(|c| c * c).sum::<f64>().sqrt();
            (-(t[0] * n[0] + t[1] * n[1] + t[2] * n[2]), magnitude)
        };
        let (pressure, shear) = traction(&before);
        assert!(shear > 0.25 * pressure);

        let mut capped = before;
        cap_shear_traction(&mut capped, &n, 0.25);
        let (p, s) = traction(&capped);
        assert!((p - pressure).abs() < 1e-12 && (s - 0.25 * pressure).abs() < 1e-12);
        assert!((capped[0] - before[0]).abs() < 1e-12);

        let mut rough = before;
        cap_shear_traction(&mut rough, &n, 2.0);
        assert_eq!(rough, before);
    }

    #[test]
    fn no_slip_wall_gradient_doubles_strain_and_keeps_spin() {
        let l = [1.0, 2.0, -3.0, 4.0, -5.0, 6.0, 0.5, -7.0, 8.0];
        let wall = no_slip_wall_gradient(&l);
        for a in 0..3 {
            for b in 0..3 {
                let part = |m: &[f64; 9], sign: f64| 0.5 * (m[a * 3 + b] + sign * m[b * 3 + a]);
                assert_eq!(part(&wall, 1.0), 2.0 * part(&l, 1.0));
                assert_eq!(part(&wall, -1.0), part(&l, -1.0));
            }
        }
    }

    #[test]
    fn invert_3x3_exact_and_singular_guard() {
        let m = [2.0, 0.5, 0.0, 0.5, 1.5, 0.25, 0.0, 0.25, 1.0];
        let inv = invert_3x3(&m).expect("well-conditioned SPD matrix must invert");
        for i in 0..3 {
            for j in 0..3 {
                let prod = m[i * 3] * inv[j] + m[i * 3 + 1] * inv[3 + j] + m[i * 3 + 2] * inv[6 + j];
                let expect = if i == j { 1.0 } else { 0.0 };
                assert!((prod - expect).abs() < 1e-14);
            }
        }
        // Nearly singular free-surface splash tensor falls back to None.
        let singular = [0.01, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
        assert!(invert_3x3(&singular).is_none());
    }

    #[test]
    fn neumaier_add_is_order_independent() {
        let vals = [1.0e16, 1.0, -1.0e16, 0.25, 0.75];
        let mut s1 = 0.0;
        let mut c1 = 0.0;
        for &v in &vals {
            neumaier_add(&mut s1, &mut c1, v);
        }
        let mut s2 = 0.0;
        let mut c2 = 0.0;
        for &v in vals.iter().rev() {
            neumaier_add(&mut s2, &mut c2, v);
        }
        assert_eq!(s1 + c1, 2.0);
        assert_eq!(s2 + c2, 2.0);
    }

    #[test]
    fn density_floor_and_knudsen_cutoff_behave_physically() {
        let mat = MaterialParams::glass_beads_v0();
        let guard = SphDiluteGuard::default();
        let h = 1.3 * 0.005;

        let rho_min = density_floor(&mat, &guard);
        assert!(rho_min > 0.0);
        assert!((rho_min - 0.01 * mat.rho_c).abs() < 1e-12);

        // Moderately dilute granular gas (Phi = 0.4, as in haff_cooling/shear_heating):
        // deep continuum regime (Kn << 1), NOT cut off.
        let kn_gas = granular_knudsen(1000.0, h, &mat);
        assert!(kn_gas > 0.0 && kn_gas < 0.05, "Kn at Phi=0.4 was {kn_gas}");
        assert!(!is_dilute_ballistic(1000.0, h, &mat, &guard));

        // Very dilute ejecta (Phi = 0.006, rho = rho_min): strictly ballistic (Kn >= 1).
        let kn_dilute = granular_knudsen(rho_min, h, &mat);
        assert!(kn_dilute > 1.0, "Kn at rho_min was {kn_dilute}");
        assert!(is_dilute_ballistic(rho_min, h, &mat, &guard));
        assert!(is_dilute_ballistic(0.0, h, &mat, &guard));
        assert!(is_dilute_ballistic(-5.0, h, &mat, &guard));
    }

    #[test]
    fn sph_integrate_density_enforces_strict_positivity_and_skips_driven_boundaries() {
        let app = run_density_step(0.0);
        let mat = MaterialParams::glass_beads_v0();
        let rho_min = density_floor(&mat, &SphDiluteGuard::default());
        let reg = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let sph = reg.expect::<SphAtom>("test_check");
        assert_eq!(sph.density[0].to_bits(), rho_min.to_bits());
        assert_eq!(sph.density[1], mat.rho_c);
        assert_eq!(sph.density[2], mat.rho_c, "driven boundary must skip continuity integration");
    }

    #[test]
    #[should_panic(expected = "non-finite density: tag=73 position=[1.25, -2.0, 3.5]")]
    fn nonfinite_density_stops_on_nan_drho_dt() {
        run_density_step(f64::NAN);
    }

    fn run_density_step(drho_dt: f64) -> App {
        let mut app = App::new();
        let mut atom = Atom::new();
        atom.dt = 1.0e-3;
        app.add_resource(atom);
        app.add_resource(CommResource(Box::new(
            soil_core::SingleProcessComm::new(),
        )));
        app.add_resource(AtomDataRegistry::new());
        soil_core::register_atom_data!(&mut app, SphAtom::new());

        let mut table = SphMaterialTable::new();
        let mat = MaterialParams::glass_beads_v0();
        table.add("glass", mat);
        let guard = SphDiluteGuard::default();

        // Push 3 particles:
        // 0: fluid under violent expansion (would go strongly negative without floor)
        // 1: fluid with the supplied density rate
        // 2: driven moving rigid boundary (is_boundary = 2.0, must be skipped)
        {
            let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
            let atom_cell = app.resource_cell(std::any::TypeId::of::<Atom>()).unwrap();
            let mut atom_box = atom_cell.borrow_mut();
            let atom = atom_box.downcast_mut::<Atom>().unwrap();
            let mut store = soil_core::ParticleStore::new(atom, &registry);
            for _ in 0..3 {
                store.push_default_local(3).unwrap();
            }
            atom.tag[1] = 73;
            atom.pos[1] = [1.25, -2.0, 3.5];
            let mut sph = registry.expect_mut::<SphAtom>("test_setup");
            for i in 0..3 {
                sph.density[i] = mat.rho_c;
                sph.h[i] = 0.0065;
                sph.particle_mass[i] = mat.rho_c * 0.005_f64.powi(3);
            }
            sph.is_boundary[0] = 0.0;
            sph.drho_dt[0] = -1.0e9;

            sph.is_boundary[1] = 0.0;
            sph.drho_dt[1] = drho_dt;

            sph.is_boundary[2] = 2.0;
            sph.drho_dt[2] = -1.0e9;
        }

        app.add_resource(table);
        app.add_resource(guard);
        app.add_update_system(sph_integrate_density, ParticleSimScheduleSet::PreForce);
        app.organize_systems();
        app.run();
        app
    }

    #[test]
    fn sph_temperature_update_cuts_off_ballistic_ejecta_and_preserves_dense_gas() {
        let app = run_temperature_step(0.0);
        let reg = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let sph = reg.expect::<SphAtom>("test_check");
        assert_eq!(sph.temperature[0], 0.0, "ballistic ejecta T_g must be cut off to 0");
        assert!(
            sph.temperature[1] > 0.0 && sph.temperature[1] < 0.01,
            "dense gas must cool smoothly: got {}",
            sph.temperature[1]
        );
    }

    #[test]
    fn finite_negative_temperature_clamps_to_zero() {
        let app = run_temperature_step(-1.0e9);
        let reg = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let sph = reg.expect::<SphAtom>("test_check");
        assert_eq!(sph.temperature[1].to_bits(), 0.0_f64.to_bits());
    }

    #[test]
    #[should_panic(expected = "non-finite granular temperature: tag=73 position=[1.25, -2.0, 3.5]")]
    fn nonfinite_temperature_stops_on_infinite_lap_t() {
        run_temperature_step(f64::INFINITY);
    }

    fn run_temperature_step(lap_t: f64) -> App {
        let mut app = App::new();
        let mut atom = Atom::new();
        atom.dt = 1.0e-5;
        app.add_resource(atom);
        app.add_resource(CommResource(Box::new(
            soil_core::SingleProcessComm::new(),
        )));
        app.add_resource(AtomDataRegistry::new());
        soil_core::register_atom_data!(&mut app, SphAtom::new());

        let mut table = SphMaterialTable::new();
        let mat = MaterialParams::glass_beads_v0();
        table.add("glass", mat);
        let guard = SphDiluteGuard::default();

        {
            let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
            let atom_cell = app.resource_cell(std::any::TypeId::of::<Atom>()).unwrap();
            let mut atom_box = atom_cell.borrow_mut();
            let atom = atom_box.downcast_mut::<Atom>().unwrap();
            let mut store = soil_core::ParticleStore::new(atom, &registry);
            for _ in 0..2 {
                store.push_default_local(2).unwrap();
            }
            atom.tag[1] = 73;
            atom.pos[1] = [1.25, -2.0, 3.5];
            let mut sph = registry.expect_mut::<SphAtom>("test_setup");
            // 0: dilute ballistic ejecta with huge shear and lap_t -> must cut off to T = 0.
            sph.density[0] = density_floor(&mat, &guard);
            sph.h[0] = 0.0065;
            sph.temperature[0] = 0.5;
            sph.velgrad[0] = [0.0, 500.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
            sph.lap_t[0] = 1.0e6;
            sph.is_boundary[0] = 0.0;

            // 1: homogeneous moderately dilute gas (Phi = 0.4) -> must cool via Haff's law.
            sph.density[1] = 1000.0;
            sph.h[1] = 0.0065;
            sph.temperature[1] = 0.01;
            sph.velgrad[1] = [0.0; 9];
            sph.lap_t[1] = lap_t;
            sph.is_boundary[1] = 0.0;
        }

        app.add_resource(table);
        app.add_resource(guard);
        app.add_update_system(sph_temperature_update, ParticleSimScheduleSet::PreForce);
        app.organize_systems();
        app.run();
        app
    }

    #[test]
    fn adami_extrapolation_handles_driven_moving_boundary_with_wall_acceleration() {
        let mut app = App::new();
        let mut atom = Atom::new();
        atom.dt = 1.0e-5;
        app.add_resource(atom);
        app.add_resource(AtomDataRegistry::new());
        soil_core::register_atom_data!(&mut app, SphAtom::new());

        let mut table = SphMaterialTable::new();
        let mat = MaterialParams::glass_beads_v0();
        table.add("glass", mat);

        let p_f = 500.0;
        let rho_f = 1500.2;
        let s_f = [10.0, -5.0, -5.0, 2.0, 0.0, 0.0];
        let g = [0.0, 0.0, -9.81];
        let a_w = [0.0, 0.0, 4.0];
        let l_w = [0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        {
            let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
            let atom_cell = app.resource_cell(std::any::TypeId::of::<Atom>()).unwrap();
            let mut atom_box = atom_cell.borrow_mut();
            let atom = atom_box.downcast_mut::<Atom>().unwrap();
            let mut store = soil_core::ParticleStore::new(atom, &registry);
            for _ in 0..2 {
                store.push_default_local(2).unwrap();
            }
            // Particle 0: fluid at z = 0.005 with p_f = 500 Pa, rho_f = 1500.2, dev_stress = s_f.
            // Particle 1: driven moving rigid boundary (is_boundary = 2.0) at z = 0.000
            // accelerating upward at a_w = [0, 0, +4.0] under g = [0, 0, -9.81].
            atom.pos[0] = [0.0, 0.0, 0.005];
            atom.pos[1] = [0.0, 0.0, 0.0];
            let mut sph = registry.expect_mut::<SphAtom>("test_setup");
            sph.h[0] = 0.0065;
            sph.density[0] = rho_f;
            sph.pressure[0] = p_f;
            sph.dev_stress[0] = s_f;
            sph.is_boundary[0] = 0.0;

            sph.h[1] = 0.0065;
            sph.density[1] = mat.rho_c;
            sph.pressure[1] = 0.0;
            sph.is_boundary[1] = 2.0;
            sph.boundary_acc[1] = a_w;
            sph.velgrad[1] = l_w;
        }

        // Build a minimal CSR neighbor list linking 0 <-> 1.
        let mut neighbor = Neighbor::new();
        neighbor.newton = false;
        neighbor.neighbor_offsets = vec![0, 1, 2];
        neighbor.neighbor_indices = vec![1, 0];

        app.add_resource(neighbor);
        app.add_resource(table);
        app.add_resource(SphGravity { g });
        app.add_update_system(sph_boundary_extrapolate, ParticleSimScheduleSet::PreForce);
        app.organize_systems();
        app.run();

        let reg = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let sph = reg.expect::<SphAtom>("test_check");
        // Analytic Adami Eq. (27): p_w = p_f + rho_f * (g - a_w) . (x_w - x_f)
        // Here x_w - x_f = [0, 0, -0.005], g - a_w = [0, 0, -13.81] -> +0.06905 * rho_f
        let expect_p = p_f + rho_f * (g[2] - a_w[2]) * (0.0 - 0.005);
        let expect_rho = mat.rho_c * (1.0 + expect_p / mat.k_bulk);
        assert!(
            (sph.pressure[1] - expect_p).abs() < 1e-10,
            "got {}, expected {}",
            sph.pressure[1],
            expect_p
        );
        assert!(
            (sph.density[1] - expect_rho).abs() < 1e-10,
            "got {}, expected {}",
            sph.density[1],
            expect_rho
        );
        // The wall carries its own stress at p_w; nothing is copied from the fluid stress s_f.
        let gradient = no_slip_wall_gradient(&l_w);
        let own = update_stress(&[0.0; 6], &gradient, expect_rho, 1.0e-5, &mat).dev_stress;
        assert!(own[4] > 0.9 * mat.mu_s * expect_p);
        for k in 0..6 {
            assert!((sph.dev_stress[1][k] - own[k]).abs() < 1e-9);
            assert!((sph.dev_stress_elastic[1][k] - own[k]).abs() < 1e-9);
        }
    }
}
