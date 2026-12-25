//! Newtonian weakly-compressible fluid (WCSPH) constitutive law.
//!
//! Pure, substrate-free, allocation-free `f64` kernels for weakly-compressible
//! Newtonian fluids:
//!
//! 1. **Tait equation of state** (Batchelor 1967; Monaghan 1994, J. Comput. Phys.
//!    110, 399–406):
//!    ```text
//!    p(ρ) = B [ (ρ / ρ_0)^γ − 1 ] + p_b,    B = ρ_0 c_0² / γ
//!    ```
//!    with exact inverse `ρ(p) = ρ_0 [ 1 + (p − p_b) / B ]^(1/γ)` for hydrostatic
//!    initialization and Adami et al. (2012) wall pressure extrapolation.
//! 2. **Marrone et al. (2011) gradient-consistent δ-SPH density diffusion**
//!    (Comput. Methods Appl. Mech. Engrg. 200, 1526–1542, Eq. 6):
//!    ```text
//!    Δ(dρ_i/dt)_j = δ h c_0 V_j ψ_ij · ∇_i W_ij,
//!    ψ_ij = 2 (ρ_i − ρ_j) r_ij / (|r_ij|² + 0.01 h²) − (⟨∇ρ⟩^L_i + ⟨∇ρ⟩^L_j),
//!    ```
//!    where `r_ij = x_i − x_j`. Vanishes identically for any linear density field
//!    (in the `η → 0` limit) while damping high-frequency acoustic pressure noise.
//! 3. **Morris et al. (1997) laminar viscous force** (J. Comput. Phys. 136,
//!    214–226, Eq. 22):
//!    ```text
//!    F_ij^visc = m_i m_j [ (μ_i + μ_j) / (ρ_i ρ_j) ] [ (r_ij · ∇_i W_ij) / (|r_ij|² + 0.01 h²) ] v_ij,
//!    ```
//!    where `v_ij = v_i − v_j`. Exactly antisymmetric (`F_ji = −F_ij`), conserving
//!    linear momentum to machine precision, and strictly dissipative
//!    (`F_ij · v_ij ≤ 0` since `r_ij · ∇_i W_ij ≤ 0`).
//!
//! All functions operate on plain `f64` scalars and `[f64; 3]` vectors with no
//! heap allocations, matching the SoA gather-loop contract of `soil_sph_physics`.

use crate::MaterialParams;

/// Parameters for a Newtonian weakly-compressible fluid (WCSPH).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NewtonianFluidParams {
    /// Reference (rest) fluid density `ρ_0` [kg/m³] (e.g. `1000.0` for water).
    pub rho_0: f64,
    /// Numerical reference sound speed `c_0` [m/s] (typically `≥ 10 v_max` so
    /// Mach `≲ 0.1` and density variations stay `≲ 1%`).
    pub c_0: f64,
    /// Tait polytropic exponent `γ` (typically `7.0` for water / liquids).
    pub gamma: f64,
    /// Dynamic shear viscosity `μ` [Pa·s] (e.g. `1.002e-3` for water at 20 °C).
    pub mu: f64,
    /// Marrone et al. (2011) δ-SPH density-diffusion coefficient `δ`
    /// (typically `0.1`; `0.0` disables density diffusion).
    pub delta_sph: f64,
    /// Optional constant background pressure `p_b` \[Pa\] (default `0.0` for
    /// free-surface flows; positive for confined internal flows such as
    /// Couette/Poiseuille to suppress tensile clumping).
    pub p_background: f64,
    /// If `true`, clamp negative pressures to `0.0` (standard for free-surface
    /// flows without cohesion). Set `false` for confined flows with `p_b ≥ 0`.
    pub clamp_negative_pressure: bool,
    /// If `true`, apply Morris viscous shear on fluid–boundary pairs using the
    /// Adami et al. (2012) Eq. (22) extrapolated no-slip dummy velocity
    /// `ṽ_w = 2 v_w − ⟨v_f⟩`. If `false`, walls are free-slip.
    pub no_slip_walls: bool,
}

impl NewtonianFluidParams {
    /// Standard liquid water at 20 °C (`ρ_0 = 1000 kg/m³`, `γ = 7`,
    /// `μ = 1.002e-3 Pa·s`, `δ = 0.1`, free-surface `p_b = 0`, free-slip walls)
    /// with caller-chosen numerical sound speed `c_0` [m/s].
    #[inline]
    pub fn water(c_0: f64) -> Self {
        Self {
            rho_0: 1000.0,
            c_0,
            gamma: 7.0,
            mu: 1.002e-3,
            delta_sph: 0.1,
            p_background: 0.0,
            clamp_negative_pressure: true,
            no_slip_walls: false,
        }
    }

    /// Tait reference pressure modulus `B = ρ_0 c_0² / γ` \[Pa\].
    #[inline]
    pub fn tait_b(&self) -> f64 {
        self.rho_0 * self.c_0 * self.c_0 / self.gamma
    }

    /// Reference kinematic viscosity `ν = μ / ρ_0` [m²/s].
    #[inline]
    pub fn kinematic_viscosity(&self) -> f64 {
        self.mu / self.rho_0
    }

    /// Local acoustic speed `c(ρ) = c_0 (ρ / ρ_0)^((γ − 1)/2)` [m/s].
    #[inline]
    pub fn sound_speed_at(&self, rho: f64) -> f64 {
        let ratio = (rho / self.rho_0).max(0.0);
        self.c_0 * ratio.powf(0.5 * (self.gamma - 1.0))
    }

    /// Standard explicit WCSPH timestep bound \[s\]:
    /// `min(0.25 h / c_0, 0.125 h² / ν, 0.25 √(h / |g|))`.
    #[inline]
    pub fn cfl_dt(&self, h: f64, g_mag: f64) -> f64 {
        let mut dt = 0.25 * h / self.c_0;
        let nu = self.kinematic_viscosity();
        if nu > 0.0 {
            dt = dt.min(0.125 * h * h / nu);
        }
        if g_mag > 0.0 {
            dt = dt.min(0.25 * (h / g_mag).sqrt());
        }
        dt
    }
}

/// Tait equation of state (Batchelor 1967; Monaghan 1994):
/// `p(ρ) = B [ (ρ / ρ_0)^γ − 1 ] + p_b`, with `B = ρ_0 c_0² / γ`.
///
/// Compression-positive. Clamps to `p ≥ 0` when `params.clamp_negative_pressure`
/// is enabled.
#[inline]
pub fn tait_pressure(rho: f64, params: &NewtonianFluidParams) -> f64 {
    let ratio = (rho / params.rho_0).max(0.0);
    let b = params.tait_b();
    let p = b * (ratio.powf(params.gamma) - 1.0) + params.p_background;
    if params.clamp_negative_pressure {
        p.max(0.0)
    } else {
        p
    }
}

/// Exact inverse of [`tait_pressure`]:
/// `ρ(p) = ρ_0 [ 1 + (p − p_b) / B ]^(1/γ)`.
///
/// Used for hydrostatic initialization and Adami et al. (2012) wall boundary
/// pressure-to-density inversion. Guards against non-positive bases when
/// `p − p_b ≤ −B`.
#[inline]
pub fn tait_density_from_pressure(p: f64, params: &NewtonianFluidParams) -> f64 {
    let b = params.tait_b();
    let base = (1.0 + (p - params.p_background) / b).max(1.0e-12);
    params.rho_0 * base.powf(1.0 / params.gamma)
}

/// Local EOS slope `dp/dρ = c_0² (ρ / ρ_0)^(γ − 1)` [m²/s²].
#[inline]
pub fn tait_dp_drho(rho: f64, params: &NewtonianFluidParams) -> f64 {
    let ratio = (rho / params.rho_0).max(0.0);
    params.c_0 * params.c_0 * ratio.powf(params.gamma - 1.0)
}

/// Exact weakly-compressible Tait hydrostatic density profile `ρ(z)` solving
/// `dp/dz = −ρ(p) g` with `p(z_top) = p_b`:
///
/// ```text
/// (ρ(z) / ρ_0)^(γ − 1) = 1 + ((γ − 1) / c_0²) g (z_top − z)
/// ```
///
/// Reduces to the incompressible hydrostatic law `p(z) = ρ_0 g (z_top − z) + p_b`
/// as `c_0 → ∞` (differing by `O(g H / c_0²)`).
#[inline]
pub fn tait_hydrostatic_density(depth: f64, g_mag: f64, params: &NewtonianFluidParams) -> f64 {
    let d = depth.max(0.0);
    let gm1 = params.gamma - 1.0;
    if gm1.abs() < 1.0e-12 {
        // Isothermal limit γ → 1: ρ(d) = ρ_0 exp(g d / c_0²)
        params.rho_0 * (g_mag * d / (params.c_0 * params.c_0)).exp()
    } else {
        let x = gm1 * g_mag * d / (params.c_0 * params.c_0);
        // For 1 < γ < 2 the exponent exceeds one and amplifies rounding in 1 + x.
        if gm1 > 0.0 && gm1 < 1.0 && x > 0.0 {
            params.rho_0 * (x.ln_1p() / gm1).exp()
        } else {
            let base = (1.0 + x).max(1.0e-12);
            params.rho_0 * base.powf(1.0 / gm1)
        }
    }
}

/// Pairwise Marrone et al. (2011) gradient-consistent δ-SPH density-diffusion
/// contribution to `dρ_i/dt` from neighbor `j`:
///
/// ```text
/// Δ(dρ_i/dt)_j = δ h c_0 V_j [ 2 (ρ_i − ρ_j) r_ij / (|r_ij|² + 0.01 h²)
///                              − (⟨∇ρ⟩^L_i + ⟨∇ρ⟩^L_j) ] · ∇_i W_ij,
/// ```
///
/// where `dx = x_i − x_j`, `gradw = ∇_i W_ij` (pointing along `−dx`), and
/// `vol_j = m_j / ρ_j`. Returns `0.0` when `params.delta_sph ≤ 0.0`.
#[inline]
#[allow(clippy::too_many_arguments)]
pub fn marrone_delta_sph_drho_dt(
    rho_i: f64,
    rho_j: f64,
    grad_rho_i: [f64; 3],
    grad_rho_j: [f64; 3],
    dx: [f64; 3],
    gradw: [f64; 3],
    h: f64,
    vol_j: f64,
    params: &NewtonianFluidParams,
) -> f64 {
    if params.delta_sph <= 0.0 {
        return 0.0;
    }
    let r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
    let inv_r2 = 1.0 / (r2 + 0.01 * h * h);
    let coeff = 2.0 * (rho_i - rho_j) * inv_r2;
    let psi_dot_gw = (coeff * dx[0] - (grad_rho_i[0] + grad_rho_j[0])) * gradw[0]
        + (coeff * dx[1] - (grad_rho_i[1] + grad_rho_j[1])) * gradw[1]
        + (coeff * dx[2] - (grad_rho_i[2] + grad_rho_j[2])) * gradw[2];
    params.delta_sph * h * params.c_0 * vol_j * psi_dot_gw
}

/// Pairwise Morris, Fox & Zhu (1997) laminar viscous force `F_ij^visc` \[N\]
/// exerted on particle `i` by neighbor `j`:
///
/// ```text
/// F_ij^visc = m_i m_j [ (μ_i + μ_j) / (ρ_i ρ_j) ]
///             [ (r_ij · ∇_i W_ij) / (|r_ij|² + 0.01 h²) ] v_ij,
/// ```
///
/// where `dx = x_i − x_j`, `v_ij = v_i − v_j`, and `gradw = ∇_i W_ij`.
/// Satisfies exact Newton's third law (`F_ji = −F_ij`) and is strictly
/// dissipative (`F_ij · v_ij ≤ 0`) for any decreasing radial kernel
/// (`r_ij · ∇_i W_ij ≤ 0`).
#[inline]
#[allow(clippy::too_many_arguments)]
pub fn morris_viscous_force(
    m_i: f64,
    m_j: f64,
    rho_i: f64,
    rho_j: f64,
    mu_i: f64,
    mu_j: f64,
    dx: [f64; 3],
    v_ij: [f64; 3],
    gradw: [f64; 3],
    h: f64,
) -> [f64; 3] {
    let mu_sum = mu_i + mu_j;
    if mu_sum <= 0.0 || rho_i <= 0.0 || rho_j <= 0.0 {
        return [0.0; 3];
    }
    let r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
    let rdotgw = dx[0] * gradw[0] + dx[1] * gradw[1] + dx[2] * gradw[2];
    let factor = m_i * m_j * (mu_sum / (rho_i * rho_j)) * (rdotgw / (r2 + 0.01 * h * h));
    [factor * v_ij[0], factor * v_ij[1], factor * v_ij[2]]
}

/// Unified per-material constitutive model selector.
///
/// Allows `soil_sph_atom` and `soil_sph_physics` to dispatch cleanly between
/// granular elasto-viscoplastic media and Newtonian weakly-compressible fluids
/// with zero heap allocation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ConstitutiveModel {
    /// Dunatunga–Kamrin μ(I) + Lun/Gidaspow kinetic-theory granular medium.
    Granular(MaterialParams),
    /// Weakly-compressible Newtonian fluid (Tait EOS + Marrone δ-SPH + Morris viscosity).
    Newtonian(NewtonianFluidParams),
}

impl ConstitutiveModel {
    /// True if this material uses the Newtonian WCSPH model.
    #[inline]
    pub fn is_newtonian(&self) -> bool {
        matches!(self, ConstitutiveModel::Newtonian(_))
    }

    /// Reference / critical density (`ρ_c` for granular, `ρ_0` for Newtonian) [kg/m³].
    #[inline]
    pub fn ref_density(&self) -> f64 {
        match self {
            ConstitutiveModel::Granular(m) => m.rho_c,
            ConstitutiveModel::Newtonian(f) => f.rho_0,
        }
    }

    /// Reference sound speed (`sqrt(K/ρ_c)` for granular, `c_0` for Newtonian) [m/s].
    #[inline]
    pub fn sound_speed(&self) -> f64 {
        match self {
            ConstitutiveModel::Granular(m) => m.sound_speed(),
            ConstitutiveModel::Newtonian(f) => f.c_0,
        }
    }

    /// Equation-of-state pressure `p(ρ)` \[Pa\] (compression-positive).
    #[inline]
    pub fn eos_pressure(&self, rho: f64) -> f64 {
        match self {
            ConstitutiveModel::Granular(m) => crate::pressure(rho, m),
            ConstitutiveModel::Newtonian(f) => tait_pressure(rho, f),
        }
    }

    /// Inverse EOS density `ρ(p)` [kg/m³].
    #[inline]
    pub fn density_from_pressure(&self, p: f64) -> f64 {
        match self {
            ConstitutiveModel::Granular(m) => m.rho_c * (1.0 + p.max(0.0) / m.k_bulk),
            ConstitutiveModel::Newtonian(f) => tait_density_from_pressure(p, f),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tait_eos_roundtrip_derivative_and_clamping() {
        let mut water = NewtonianFluidParams::water(20.0);
        // At reference density, p == p_background == 0.
        assert!((tait_pressure(water.rho_0, &water) - 0.0).abs() < 1e-12);
        // Positive compression round-trips exactly through inverse EOS.
        for &rho in &[1000.5, 1001.0, 1005.0, 1010.0] {
            let p = tait_pressure(rho, &water);
            let rho_back = tait_density_from_pressure(p, &water);
            assert!(
                (rho_back - rho).abs() < 1e-10,
                "roundtrip failed for rho={rho}: p={p}, rho_back={rho_back}"
            );
            // Finite-difference check on dp/dρ (strictly inside ρ > ρ_0).
            let eps = 1e-5;
            let fd = (tait_pressure(rho + eps, &water) - tait_pressure(rho - eps, &water))
                / (2.0 * eps);
            let analytic = tait_dp_drho(rho, &water);
            assert!(
                (fd - analytic).abs() / analytic < 1e-6,
                "dp/drho mismatch at rho={rho}: fd={fd}, analytic={analytic}"
            );
        }
        // Negative-pressure clamping for free-surface water.
        assert_eq!(tait_pressure(995.0, &water), 0.0);

        // Unclamped with background pressure (confined flow).
        water.clamp_negative_pressure = false;
        water.p_background = 500.0;
        let p_low = tait_pressure(999.0, &water);
        assert!(p_low < 500.0);
        assert!((tait_density_from_pressure(p_low, &water) - 999.0).abs() < 1e-10);
    }

    #[test]
    fn tait_hydrostatic_profile_satisfies_dp_dz_equals_minus_rho_g() {
        let water = NewtonianFluidParams::water(20.0);
        let g = 9.81;
        let eps = 1e-6;
        for &depth in &[0.05, 0.25, 1.0, 5.0] {
            let rho = tait_hydrostatic_density(depth, g, &water);
            let p_plus = tait_pressure(tait_hydrostatic_density(depth + eps, g, &water), &water);
            let p_minus = tait_pressure(tait_hydrostatic_density(depth - eps, g, &water), &water);
            let dp_ddepth = (p_plus - p_minus) / (2.0 * eps);
            assert!(
                (dp_ddepth - rho * g).abs() / (rho * g) < 1e-7,
                "hydrostatic ODE failed at depth={depth}: dp/dd={dp_ddepth}, rho*g={}",
                rho * g
            );
        }
    }

    #[test]
    fn marrone_delta_sph_vanishes_on_linear_field_and_damps_spikes() {
        let water = NewtonianFluidParams::water(20.0);
        let h = 0.013;
        let vol_j = 0.01_f64.powi(3);
        let dx = [0.01, -0.005, 0.004];
        // Radial inward gradient ∇W = −c * dx (c > 0)
        let gradw = [-1.0e5 * dx[0], -1.0e5 * dx[1], -1.0e5 * dx[2]];

        // 1. Arbitrary linear density field ρ(x) = ρ_0 + g · x:
        //    ρ_i − ρ_j = g · dx, ⟨∇ρ⟩_i = ⟨∇ρ⟩_j = g.
        //    Exact cancellation up to the 0.01 h² regularization factor.
        let grad_lin = [12.0, -7.5, -24.5];
        let drho_lin = grad_lin[0] * dx[0] + grad_lin[1] * dx[1] + grad_lin[2] * dx[2];
        let flux_lin = marrone_delta_sph_drho_dt(
            1000.0 + drho_lin,
            1000.0,
            grad_lin,
            grad_lin,
            dx,
            gradw,
            h,
            vol_j,
            &water,
        );
        // Compare against uncompensated Molteni–Colagrossi flux (zero gradients).
        let flux_mc = marrone_delta_sph_drho_dt(
            1000.0 + drho_lin,
            1000.0,
            [0.0; 3],
            [0.0; 3],
            dx,
            gradw,
            h,
            vol_j,
            &water,
        );
        assert!(
            flux_lin.abs() < 0.02 * flux_mc.abs(),
            "Marrone δ-SPH should nearly cancel linear gradient: lin={flux_lin}, mc={flux_mc}"
        );

        // 2. Local density spike (ρ_i > ρ_j, zero gradient): must diffuse out (dρ_i/dt < 0).
        let flux_spike = marrone_delta_sph_drho_dt(
            1005.0,
            1000.0,
            [0.0; 3],
            [0.0; 3],
            dx,
            gradw,
            h,
            vol_j,
            &water,
        );
        assert!(
            flux_spike < 0.0,
            "density spike must diffuse outward (dρ_i/dt < 0), got {flux_spike}"
        );

        // 3. Disabled when delta_sph == 0.
        let mut no_diff = water;
        no_diff.delta_sph = 0.0;
        assert_eq!(
            marrone_delta_sph_drho_dt(1005.0, 1000.0, [0.0; 3], [0.0; 3], dx, gradw, h, vol_j, &no_diff),
            0.0
        );
    }

    #[test]
    fn morris_viscous_force_is_antisymmetric_and_dissipative() {
        let h = 0.013;
        let dx = [0.008, -0.004, 0.003];
        let gradw_ij = [-2.0e5 * dx[0], -2.0e5 * dx[1], -2.0e5 * dx[2]];
        let gradw_ji = [-gradw_ij[0], -gradw_ij[1], -gradw_ij[2]];
        let vij = [0.5, -0.2, 0.1];
        let vji = [-vij[0], -vij[1], -vij[2]];

        let f_ij = morris_viscous_force(1e-3, 1.2e-3, 1000.0, 1002.0, 0.01, 0.02, dx, vij, gradw_ij, h);
        let f_ji = morris_viscous_force(
            1.2e-3,
            1e-3,
            1002.0,
            1000.0,
            0.02,
            0.01,
            [-dx[0], -dx[1], -dx[2]],
            vji,
            gradw_ji,
            h,
        );

        // Exact Newton's third law: F_ij + F_ji == 0.
        for d in 0..3 {
            assert!(
                (f_ij[d] + f_ji[d]).abs() < 1e-18,
                "Newton's 3rd law violated in dim {d}: f_ij={}, f_ji={}",
                f_ij[d],
                f_ji[d]
            );
        }

        // Strictly dissipative: F_ij · v_ij < 0.
        let power = f_ij[0] * vij[0] + f_ij[1] * vij[1] + f_ij[2] * vij[2];
        assert!(power < 0.0, "Morris viscous force must dissipate energy, got power={power}");

        // Zero for uniform velocity.
        let f_zero = morris_viscous_force(1e-3, 1e-3, 1000.0, 1000.0, 0.01, 0.01, dx, [0.0; 3], gradw_ij, h);
        assert_eq!(f_zero, [0.0; 3]);
    }
}

#[cfg(test)]
mod fleet_regression {
    use super::{tait_hydrostatic_density, NewtonianFluidParams};

    #[test]
    fn hydrostatic_density_near_isothermal_preserves_small_increment() {
        let mut fluid = NewtonianFluidParams::water(20.0);
        fluid.gamma = 1.0 + 1.0 / 68_719_476_736.0;
        // 70-digit decimal evaluation of 1000 * (1 + 1/(200 * 2^36))^(2^36).
        let expected = 1_005.012_520_859_400_9;
        let rho = tait_hydrostatic_density(0.2, 10.0, &fluid);
        assert!((rho - expected).abs() < 1e-12, "rho={rho}, expected={expected}");
    }

    #[test]
    fn hydrostatic_density_gamma_two_is_linear() {
        let mut fluid = NewtonianFluidParams::water(20.0);
        fluid.gamma = 2.0;
        // At gamma = 2 the density increase is rho_0 * g * depth / c_0².
        let rho = tait_hydrostatic_density(0.2, 10.0, &fluid);
        assert!((rho - 1005.0).abs() < 1e-12, "rho={rho}, expected=1005");
    }

    #[test]
    fn hydrostatic_density_just_outside_isothermal_cutoff_at_one_mm() {
        let mut fluid = NewtonianFluidParams::water(20.0);
        fluid.gamma = 1.0 + 1.0e-12;
        // First f64 above the cutoff: x ≈ 2.45e-17, so 1 + x rounds to 1.
        // Direct Tait power evaluated at 70 decimal digits with the f64 inputs.
        let expected = 1_000.024_525_300_740_3;
        let rho = tait_hydrostatic_density(0.001, 9.81, &fluid);
        assert!((rho - expected).abs() < 1e-12, "rho={rho}, expected={expected}");
    }

    #[test]
    fn hydrostatic_density_default_water_matches_sixth_root() {
        let water = NewtonianFluidParams::water(20.0);
        // 1000 * (1 + 6 * 9.81 * 0.2 / 400)^(1/6), evaluated at 70 digits.
        let expected = 1_004.845_912_137_932_3;
        let rho = tait_hydrostatic_density(0.2, 9.81, &water);
        assert!((rho - expected).abs() < 1e-12, "rho={rho}, expected={expected}");
    }
}
