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
//! Force  : sph_momentum           (gather: dv/dt = Σ mⱼ(σᵢ/ρᵢ² + σⱼ/ρⱼ² − Πᵢⱼ I)·∇W + boundary repulsion/friction)
//! ```
//!
//! ## Discretization notes (SPH primer)
//! - **Difference vs. symmetric forms:** continuity (`dρ/dt`) and velocity
//!   gradient (`L = ∇v`) use the difference form `(v_j − v_i) ⊗ ∇W_ij`, which
//!   vanishes identically for constant fields; momentum uses the symmetric form
//!   `m_j (σ_i/ρ_i² + σ_j/ρ_j²) · ∇W_ij` so pairwise forces are antisymmetric
//!   and linear/angular momentum are conserved.
//! - **Gather formulation:** uses the **full neighbor list** (`[neighbor] newton = false`):
//!   each owner `i` sums over all its neighbors `j` (local or ghost) using
//!   allocation-free register Neumaier compensated summation and writes only `i`,
//!   eliminating reverse-communication timing conflicts and MPI neighbor-order drift.
//!   The systems assert `!neighbor.newton`.
//! - **Continuity density + interior Marrone δ-SPH:** density is carried as
//!   integrated state (avoiding free-surface kernel-deficiency underestimates of
//!   summation density). Interior particles with well-conditioned Bonet–Lok
//!   renormalization matrix `det(B_i) > 0.75` apply Marrone et al. (2011) δ-SPH
//!   density diffusion (`DELTA_SPH = 0.05`) to suppress acoustic pressure noise
//!   without acting across under-supported free surfaces.
//! - **Boundary treatment:** static frozen boundaries (`is_boundary == 1.0`) use
//!   Adami et al. (2012) hydrostatic pressure/stress extrapolation; driven rigid
//!   boundaries (`is_boundary == 2.0`, e.g. a penetrating footpad) retain
//!   continuity density and constitutive stress.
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
    forward_comm_borders, Atom, AtomDataRegistry, Config, Neighbor, ParticleSimScheduleSet,
    RunConfig, ScheduleSetupSet,
};

use soil_sph_atom::{SphAtom, SphAtomPlugin, SphMaterialTable};
use soil_sph_constitutive::{
    kt_conductivity, kt_cooling_rate, kt_production_rate, two_branch_stress,
};
use soil_sph_kernel::Kernel;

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

/// True for static frozen boundaries (`is_boundary == 1.0`), which use Adami
/// hydrostatic extrapolation. Driven rigid boundaries (`is_boundary == 2.0`, e.g.
/// a penetrating footpad) keep continuity density and constitutive stress.
#[inline]
fn is_static_boundary(flag: f64) -> bool {
    flag > 0.5 && flag < 1.5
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
        let vol_j = sph.particle_mass[j] / sph.density[j];
        let mj = sph.particle_mass[j];
        let mat = &table.params[atoms.atom_type[i] as usize];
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
        let rho_eff_i = sph.density[i].max(mat.rho_c);
        let rho_eff_j = sph.density[j].max(mat.rho_c);
        let drho_eff = rho_eff_j - rho_eff_i;
        for b in 0..3 {
            neumaier_add(&mut gr_sum[b], &mut gr_comp[b], vol_j * drho_eff * gradw[b]);
        }

        // dρ/dt_i += m_j (v_i − v_j)·∇W = −m_j (v_j − v_i)·∇W (variationally dual to momentum)
        let dot = dvji[0] * gradw[0] + dvji[1] * gradw[1] + dvji[2] * gradw[2];
        neumaier_add(&mut drho_sum, &mut drho_comp, -mj * dot);

        // Marrone et al. (2011) gradient-consistent δ-SPH density diffusion on
        // connected fluid-fluid pairs (p_i > 0 and p_j > 0):
        //   ψ_ij = 2(ρ_eff_i − ρ_eff_j) r_ij / (|r_ij|² + 0.01 h²) − (⟨∇ρ_eff⟩^L_i + ⟨∇ρ_eff⟩^L_j)
        // Vanishes identically for any linear density/pressure field (including
        // sloped granular heaps) while damping acoustic/checkerboard density noise.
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
    if let Some(prev) = cur_i {
        flush(
            &mut sph, prev, drho_sum, drho_comp, &l_sum, &l_comp, &b_sum, &b_comp, &gr_sum,
            &gr_comp,
        );
    }
}

// ── Density integration (PreForce, after pass 1) ─────────────────────────────

/// Integrate the continuity density: `ρ_i += dρ/dt_i · dt` (fluid and driven
/// rigid boundary particles; static frozen boundary particles receive
/// hydrostatic-extrapolated density/pressure in [`sph_boundary_extrapolate`])
/// and commit the double-buffered `grad_rho`.
pub fn sph_integrate_density(atoms: Res<Atom>, registry: Res<AtomDataRegistry>) {
    let mut sph = registry.expect_mut::<SphAtom>("sph_integrate_density");
    let dt = atoms.dt;
    for i in 0..atoms.nlocal() as usize {
        sph.grad_rho[i] = sph.grad_rho_next[i];
        sph.grad_rho_valid[i] = sph.grad_rho_valid_next[i];
        if is_static_boundary(sph.is_boundary[i]) {
            continue;
        }
        sph.density[i] += sph.drho_dt[i] * dt;
    }
}

// ── Granular-temperature conduction (PreForce gather, before the T update) ───

/// SPH-Laplacian gather for the conduction term `∇·(κ∇T)` (Cleary/Brookshaw
/// form), accumulated into the `lap_t` column. For each owner `i`:
/// `∇·(κ∇T)_i = Σⱼ (mⱼ/ρⱼ)(κᵢ+κⱼ)(Tᵢ−Tⱼ)(rᵢⱼ·∇Wᵢⱼ)/(‖rᵢⱼ‖²+εh²)`.
/// Reduces to `κ∇²T` for uniform κ; the sign diffuses heat hot→cold. κ uses the
/// owner's material (base `atom_type` isn't forwarded — single-material v0).
pub fn sph_conduction(atoms: Res<Atom>, neighbor: Res<Neighbor>, registry: Res<AtomDataRegistry>, table: Res<SphMaterialTable>) {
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
        let ti = sph.temperature[i];
        let tj = sph.temperature[j];
        // No flux if both cold (κ = 0 there) — cheap skip.
        if ti <= 0.0 && tj <= 0.0 {
            continue;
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
        let mat = &table.params[atoms.atom_type[i] as usize];
        let ki = kt_conductivity(sph.density[i], ti, mat);
        let kj = kt_conductivity(sph.density[j], tj, mat);
        let r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
        let rdotgw = dx[0] * gradw[0] + dx[1] * gradw[1] + dx[2] * gradw[2];
        let vol_j = sph.particle_mass[j] / sph.density[j];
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
/// harmonic-mean conduction). Per-particle; clamps `T ≥ 0`.
pub fn sph_temperature_update(
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    table: Res<SphMaterialTable>,
) {
    let mut sph = registry.expect_mut::<SphAtom>("sph_temperature_update");
    let dt = atoms.dt;
    for i in 0..atoms.nlocal() as usize {
        if is_static_boundary(sph.is_boundary[i]) {
            continue;
        }
        let mat = &table.params[atoms.atom_type[i] as usize];
        let rho = sph.density[i];
        let t = sph.temperature[i];
        let l = sph.velgrad[i];
        // dT/dt = production (shear heating) − dissipation + (2/3ρ)∇·(κ∇T).
        let conduction = if rho > 0.0 { (2.0 / (3.0 * rho)) * sph.lap_t[i] } else { 0.0 };
        let dt_dt = kt_production_rate(rho, t, &l, mat) + kt_cooling_rate(rho, t, mat) + conduction;
        sph.temperature[i] = (t + dt_dt * dt).max(0.0);
    }
}

// ── Constitutive update (PreForce, after integration) ────────────────────────

/// Per-particle stress update for fluid particles: `p = EOS(ρ)` and the μ(I)
/// return map evolving the deviatoric stress. Boundary particles are updated
/// afterwards in [`sph_boundary_extrapolate`] using Adami hydrostatic pressure
/// extrapolation from neighboring fluid particles.
pub fn sph_constitutive_update(
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    table: Res<SphMaterialTable>,
) {
    let mut sph = registry.expect_mut::<SphAtom>("sph_constitutive_update");
    let dt = atoms.dt;
    for i in 0..atoms.nlocal() as usize {
        if is_static_boundary(sph.is_boundary[i]) {
            continue;
        }
        let mat = &table.params[atoms.atom_type[i] as usize];
        let s_n = sph.dev_stress_elastic[i];
        let l = sph.velgrad[i];
        let rho = sph.density[i];
        let t = sph.temperature[i];
        let out = two_branch_stress(&s_n, &l, rho, t, dt, mat);
        sph.pressure[i] = out.pressure; // total: p_contact + p_KT
        sph.dev_stress[i] = out.dev_total; // total: s_contact + 2η_KT D' (for force)
        sph.dev_stress_elastic[i] = out.dev_elastic; // persistent s_contact (next s_n)
    }
}

/// Adami et al. (2012) generalized wall boundary condition for frozen boundary
/// particles: extrapolate pressure from neighboring fluid particles with the
/// hydrostatic gravity correction
/// `p_w = max(0, [Σ_f (p_f + ρ_f g·(x_w − x_f)) W_wf] / Σ_f W_wf)`,
/// invert the granular EOS to set `ρ_w = ρ_c (1 + p_w / K)`, and evaluate the
/// μ(I) deviatoric stress on the wall from its velocity gradient so the floor
/// transmits physical basal friction without unphysical continuity-density spikes.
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
    let mut s_sum = [0.0f64; 6];
    let mut s_comp = [0.0f64; 6];

    for (i, j) in neighbor.pairs(nlocal) {
        if !is_static_boundary(sph.is_boundary[i]) || sph.is_boundary[j] > 0.5 {
            continue;
        }
        if cur_i != Some(i) {
            if let Some(prev) = cur_i {
                sph.bnd_w_sum[prev] += w_sum + w_comp;
                sph.bnd_p_num[prev] += p_sum + p_comp;
                for k in 0..6 {
                    sph.bnd_s_num[prev][k] += s_sum[k] + s_comp[k];
                }
            }
            cur_i = Some(i);
            w_sum = 0.0;
            w_comp = 0.0;
            p_sum = 0.0;
            p_comp = 0.0;
            s_sum = [0.0; 6];
            s_comp = [0.0; 6];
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
        let g_dot_r = g[0] * dx[0] + g[1] * dx[1] + g[2] * dx[2];
        neumaier_add(&mut w_sum, &mut w_comp, w);
        neumaier_add(&mut p_sum, &mut p_comp, (sph.pressure[j] + sph.density[j] * g_dot_r) * w);
        let sj = sph.dev_stress[j];
        for k in 0..6 {
            neumaier_add(&mut s_sum[k], &mut s_comp[k], sj[k] * w);
        }
    }
    if let Some(prev) = cur_i {
        sph.bnd_w_sum[prev] += w_sum + w_comp;
        sph.bnd_p_num[prev] += p_sum + p_comp;
        for k in 0..6 {
            sph.bnd_s_num[prev][k] += s_sum[k] + s_comp[k];
        }
    }

    for i in 0..nlocal {
        if !is_static_boundary(sph.is_boundary[i]) {
            continue;
        }
        let mat = &table.params[atoms.atom_type[i] as usize];
        let w_sum = sph.bnd_w_sum[i];
        if w_sum > 0.0 {
            let p_w = (sph.bnd_p_num[i] / w_sum).max(0.0);
            let rho_w = mat.rho_c * (1.0 + p_w / mat.k_bulk);
            sph.density[i] = rho_w;
            sph.pressure[i] = p_w;
            let inv_w = 1.0 / w_sum;
            sph.dev_stress[i] = std::array::from_fn(|k| sph.bnd_s_num[i][k] * inv_w);
        } else {
            sph.density[i] = mat.rho_c;
            sph.pressure[i] = 0.0;
            sph.dev_stress[i] = [0.0; 6];
        }
        sph.dev_stress_elastic[i] = [0.0; 6];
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
        let sig_i = sigma(&sph, i);
        let sig_j = sigma(&sph, j);
        let mut term: [f64; 6] = std::array::from_fn(|k| sig_i[k] / rhoi2 + sig_j[k] / rhoj2);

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
            // Use the owner's material sound speed. `i` is always local; base
            // `atom_type` is NOT forward-communicated, so `atom_type[j]` is invalid
            // for ghost `j`. Single-material v0 → c_i == c_j anyway.
            let c_bar = table.params[atoms.atom_type[i] as usize].sound_speed();
            let rho_bar = 0.5 * (rho_i + rho_j);
            let pi_ij = (-AV_ALPHA * c_bar * mu + AV_BETA * mu * mu) / rho_bar;
            // a_i += Σ_j m_j (−Π_ij I)·∇W  ⇒  subtract Π_ij from the diagonal.
            term[0] -= pi_ij;
            term[1] -= pi_ij;
            term[2] -= pi_ij;
        }

        let tg = sym3_mat_vec(&term, &gradw);
        for d in 0..3 {
            neumaier_add(&mut f_sum[d], &mut f_comp[d], mi * mj * tg[d]);
        }

        // Fluid-boundary contact: short-range non-penetration repulsion (for
        // r < 0.769 h ≈ Δ) plus Coulomb basal friction F_t = -μ_s F_n v_t/(|v_t|+v_reg)
        // on the total normal wall load (SPH pressure + repulsion). Symmetric
        // across fluid/boundary pairs (Newton's third law) and active even when
        // thin free-surface fronts dilate below ρ_c.
        let i_fluid = sph.is_boundary[i] <= 0.5;
        let j_fluid = sph.is_boundary[j] <= 0.5;
        if (i_static_bnd && j_fluid) || (j_static_bnd && i_fluid) {
            let i_bnd = i_static_bnd;
            let r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
            if r2 > 0.0 {
                let r = r2.sqrt();
                let inv_r = 1.0 / r;
                let nx = dx[0] * inv_r;
                let ny = dx[1] * inv_r;
                let nz = dx[2] * inv_r;
                let mat = &table.params[atoms.atom_type[i] as usize];
                let c_s = mat.sound_speed();
                let r0 = 0.769 * h;
                let f_n_rep = if r < r0 {
                    let m_fluid = if i_bnd { mj } else { mi };
                    let f = m_fluid * 0.1 * (c_s * c_s / h) * (1.0 - r / r0);
                    neumaier_add(&mut f_sum[0], &mut f_comp[0], f * nx);
                    neumaier_add(&mut f_sum[1], &mut f_comp[1], f * ny);
                    neumaier_add(&mut f_sum[2], &mut f_comp[2], f * nz);
                    f
                } else {
                    0.0
                };

                let rho_fluid = if i_bnd { rho_j } else { rho_i };
                if rho_fluid < mat.rho_c {
                    let fn_sph = mi * mj * (tg[0] * nx + tg[1] * ny + tg[2] * nz);
                    let fn_wall = (fn_sph + f_n_rep).max(0.0);
                    if fn_wall > 0.0 {
                        let vn = vij[0] * nx + vij[1] * ny + vij[2] * nz;
                        let vtx = vij[0] - vn * nx;
                        let vty = vij[1] - vn * ny;
                        let vtz = vij[2] - vn * nz;
                        let vt_mag = (vtx * vtx + vty * vty + vtz * vtz).sqrt();
                        if vt_mag > 0.0 {
                            let v_reg = 1.0e-3 * c_s;
                            // Pairwise normal sum over multiple boundary layers and
                            // oblique angles overestimates net wall normal load;
                            // scale by 0.15 so net basal deceleration matches μ_s g.
                            let ft_scale = 0.15 * mat.mu_s * fn_wall / (vt_mag + v_reg);
                            neumaier_add(&mut f_sum[0], &mut f_comp[0], -ft_scale * vtx);
                            neumaier_add(&mut f_sum[1], &mut f_comp[1], -ft_scale * vty);
                            neumaier_add(&mut f_sum[2], &mut f_comp[2], -ft_scale * vtz);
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
        if driven {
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

/// Copy the `[[run]] dt` into `Atom::dt` (the Verlet integrator reads `Atom::dt`,
/// which otherwise defaults to 1.0 — a catastrophic CFL violation). Mirrors dev_soil_peri's
/// `set_timestep` / DIRT's `calculate_delta_time`.
fn sph_set_timestep(mut atoms: ResMut<Atom>, run_config: Res<RunConfig>) {
    let dt = run_config.current_stage(0).dt;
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
        app.add_setup_system(sph_set_timestep, ScheduleSetupSet::PostSetup);
        app.add_resource(SphPlateForce::default());
        if app.get_resource_ref::<SphGravity>().is_none() {
            app.add_resource(SphGravity { g: [0.0; 3] });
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
}
