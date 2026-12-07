//! # sph_physics — the per-step SPH pipeline
//!
//! The dev_soil_sph physics tier's per-timestep work, riding the SOIL substrate. Unlike
//! DEM's single pairwise-contact pass, SPH needs **two neighbor passes** with a
//! per-particle constitutive update and a halo exchange between them
//! (`docs/architecture.md` §4):
//!
//! ```text
//! PreForce: sph_density_velgrad   (gather: dρ/dt and L = ∇v from neighbors)
//!         → sph_integrate_density (ρ += dρ/dt · dt)
//!         → sph_constitutive_update (p = EOS(ρ); μ(I) return map → dev_stress)
//!         → forward_comm_borders   ★ push fresh ρ, p, σ to ghosts
//! Force  : sph_momentum           (gather: dv/dt = Σ mⱼ(σᵢ/ρᵢ² + σⱼ/ρⱼ²)·∇W)
//! ```
//!
//! ## Gather formulation
//! Uses the **full neighbor list** (`[neighbor] newton = false`): each owner `i`
//! sums over all its neighbors `j` (local or ghost) and writes only `i`, so no
//! reverse communication is needed and each pass is self-contained. The systems
//! assert `!neighbor.newton`.
//!
//! ## v0 simplifications
//! - 3D Wendland C2 kernel, uniform smoothing length per particle.
//! - Continuity density (ρ carried as integrated state).
//! - Body force (gravity) is added separately (e.g. `dirt_fixes::GravityPlugin`).

// Index-based loops are intentional for the small fixed-size tensor algebra.
#![allow(clippy::needless_range_loop)]

use grass_app::prelude::*;
use grass_scheduler::prelude::*;

use serde::Deserialize;
use soil_core::{
    forward_comm_borders, Atom, AtomDataRegistry, Config, Neighbor, ParticleSimScheduleSet,
    RunConfig, ScheduleSetupSet,
};

use sph_atom::{SphAtom, SphAtomPlugin, SphMaterialTable};
use sph_constitutive::{
    kt_conductivity, kt_cooling_rate, kt_production_rate, two_branch_stress,
};
use sph_kernel::Kernel;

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

// ── Pass 1: density rate + velocity gradient (PreForce) ──────────────────────

/// δ-SPH density-diffusion coefficient (0.0: disabled because isotropic pressure
/// diffusion melts sloped granular heaps where ∇p ≠ ρg is balanced by shear stress).
const DELTA_SPH: f64 = 0.0;

/// Gather pass: for each owner `i`, accumulate the continuity density rate
/// `dρ/dt_i = Σⱼ mⱼ (vᵢ − vⱼ)·∇Wᵢⱼ` (plus δ-SPH density diffusion on fluid-fluid
/// pairs) and the velocity gradient `Lᵢ = Σⱼ (mⱼ/ρⱼ)(vⱼ − vᵢ) ⊗ ∇Wᵢⱼ`. Both
/// accumulators are zeroed by SOIL each step.
pub fn sph_density_velgrad(
    atoms: Res<Atom>,
    neighbor: Res<Neighbor>,
    registry: Res<AtomDataRegistry>,
    table: Res<SphMaterialTable>,
    gravity: Res<SphGravity>,
) {
    assert!(
        !neighbor.newton,
        "dev_soil_sph uses a gather formulation; set [neighbor] newton = false"
    );
    let mut sph = registry.expect_mut::<SphAtom>("sph_density_velgrad");
    let nlocal = atoms.nlocal() as usize;
    let g = gravity.g;

    for (i, j) in neighbor.pairs(nlocal) {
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
        // v_j − v_i
        let dvji = [
            atoms.vel[j][0] - atoms.vel[i][0],
            atoms.vel[j][1] - atoms.vel[i][1],
            atoms.vel[j][2] - atoms.vel[i][2],
        ];
        // L_i += vol_j (v_j − v_i) ⊗ ∇W   (row-major a*3+b)
        for a in 0..3 {
            for b in 0..3 {
                sph.velgrad[i][a * 3 + b] += vol_j * dvji[a] * gradw[b];
            }
        }
        // dρ/dt_i += m_j (v_i − v_j)·∇W = −m_j (v_j − v_i)·∇W
        let dot = dvji[0] * gradw[0] + dvji[1] * gradw[1] + dvji[2] * gradw[2];
        sph.drho_dt[i] -= mj * dot;

        // Hydrostatic-consistent δ-SPH density diffusion (Marrone et al. 2011)
        // on connected fluid-fluid pairs (p_i > 0 and p_j > 0): diffuses only
        // dynamic pressure departure `(p_i − p_j) − ρ̄ g·(x_i − x_j)` divided
        // by `c_s²`, so it vanishes in hydrostatic equilibrium and never drains
        // pressure from the dense static core into disconnected free-surface voids.
        if sph.is_boundary[i] <= 0.5
            && sph.is_boundary[j] <= 0.5
            && sph.pressure[i] > 0.0
            && sph.pressure[j] > 0.0
        {
            let r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
            let rdotgw = dx[0] * gradw[0] + dx[1] * gradw[1] + dx[2] * gradw[2];
            let c_s = table.params[atoms.atom_type[i] as usize].sound_speed();
            let g_dot_r = g[0] * dx[0] + g[1] * dx[1] + g[2] * dx[2];
            let rho_bar = 0.5 * (sph.density[i] + sph.density[j]);
            let dp_dyn = (sph.pressure[i] - sph.pressure[j]) - rho_bar * g_dot_r;
            let psi = 2.0 * (dp_dyn / (c_s * c_s)) * rdotgw / (r2 + 0.01 * h * h);
            sph.drho_dt[i] += DELTA_SPH * h * c_s * vol_j * psi;
        }
    }
}

// ── Density integration (PreForce, after pass 1) ─────────────────────────────

/// Integrate the continuity density: `ρ_i += dρ/dt_i · dt` (fluid particles only;
/// frozen boundary particles receive hydrostatic-extrapolated density/pressure
/// in [`sph_boundary_extrapolate`]).
pub fn sph_integrate_density(atoms: Res<Atom>, registry: Res<AtomDataRegistry>) {
    let mut sph = registry.expect_mut::<SphAtom>("sph_integrate_density");
    let dt = atoms.dt;
    for i in 0..atoms.nlocal() as usize {
        if sph.is_boundary[i] > 0.5 {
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
    for (i, j) in neighbor.pairs(nlocal) {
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
        sph.lap_t[i] += vol_j * (ki + kj) * (ti - tj) * rdotgw / (r2 + 0.01 * h * h);
    }
}

// ── Granular-temperature update (PreForce, after density integration) ────────

/// Evolve the granular temperature `T` (`physics-design.md` §11.2). v0 scaffolding:
/// the **homogeneous** balance `dT/dt = −Γ` (inelastic collisional cooling →
/// Haff's law). Production (`σ_KT : D`) and conduction (`∇·κ∇T`) are later
/// increments — flagged below. Per-particle; clamps `T ≥ 0`.
pub fn sph_temperature_update(
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    table: Res<SphMaterialTable>,
) {
    let mut sph = registry.expect_mut::<SphAtom>("sph_temperature_update");
    let dt = atoms.dt;
    for i in 0..atoms.nlocal() as usize {
        if sph.is_boundary[i] > 0.5 {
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
        if sph.is_boundary[i] > 0.5 {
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

    for (i, j) in neighbor.pairs(nlocal) {
        if sph.is_boundary[i] <= 0.5 || sph.is_boundary[j] > 0.5 {
            continue;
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
        sph.bnd_w_sum[i] += w;
        sph.bnd_p_num[i] += (sph.pressure[j] + sph.density[j] * g_dot_r) * w;
        let sj = sph.dev_stress[j];
        for k in 0..6 {
            sph.bnd_s_num[i][k] += sj[k] * w;
        }
    }

    for i in 0..nlocal {
        if sph.is_boundary[i] <= 0.5 {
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

/// Monaghan artificial-viscosity coefficients (linear, quadratic). Provides the
/// small numerical shock/acoustic damping that stabilizes WCSPH while letting
/// physical μ(I) friction govern the dissipation (`docs/physics-design.md` §4).
const AV_ALPHA: f64 = 0.10;
const AV_BETA: f64 = 0.20;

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

    for (i, j) in neighbor.pairs(nlocal) {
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
            atoms.force[i][d] += mi * mj * tg[d];
        }

        // Fluid-boundary contact: short-range non-penetration repulsion (for
        // r < 0.769 h ≈ Δ) plus Coulomb basal friction F_t = -μ_s F_n v_t/(|v_t|+v_reg)
        // on the total normal wall load (SPH pressure + repulsion). Symmetric
        // across fluid/boundary pairs (Newton's third law) and active even when
        // thin free-surface fronts dilate below ρ_c.
        let i_bnd = sph.is_boundary[i] > 0.5;
        let j_bnd = sph.is_boundary[j] > 0.5;
        if i_bnd != j_bnd {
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
                    atoms.force[i][0] += f * nx;
                    atoms.force[i][1] += f * ny;
                    atoms.force[i][2] += f * nz;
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
                            // oblique angles overestimates net wall normal load by ~4x;
                            // scale by 0.25 so net basal deceleration matches μ_s g.
                            let ft_scale = 0.15 * mat.mu_s * fn_wall / (vt_mag + v_reg);
                            atoms.force[i][0] -= ft_scale * vtx;
                            atoms.force[i][1] -= ft_scale * vty;
                            atoms.force[i][2] -= ft_scale * vtz;
                        }
                    }
                }
            }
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
        .add_update_system(
            sph_integrate_density.label("sph_integ_rho").after("sph_density"),
            ParticleSimScheduleSet::PreForce,
        )
        .add_update_system(
            sph_conduction.label("sph_conduction").after("sph_integ_rho"),
            ParticleSimScheduleSet::PreForce,
        )
        .add_update_system(
            sph_temperature_update.label("sph_temp").after("sph_conduction"),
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
}
