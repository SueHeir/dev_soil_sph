//! Synthetic static gauge baseline for SPHERIC Test 10, not a dynamic sloshing validation.

use soil_sph_core::prelude::{
    tait_density_from_pressure, tait_hydrostatic_density, tait_pressure, NewtonianFluidParams,
};

const G: f64 = 9.81;
const RHO_0: f64 = 1000.0;
const C_0: f64 = 30.0;
const GAMMA: f64 = 7.0;

// Integrating dp/dh = g rho_0 (1 + p/B)^(1/gamma) from p(0) = 0 gives
// (1 + p/B)^((gamma - 1)/gamma) = 1 + (gamma - 1) g h / c_0².
fn static_pressure(depth: f64) -> f64 {
    let b = RHO_0 * C_0.powi(2) / GAMMA;
    let head = (GAMMA - 1.0) * G * depth / C_0.powi(2);
    b * (GAMMA / (GAMMA - 1.0) * head.ln_1p()).exp_m1()
}

#[test]
fn fixed_gauges_match_static_pressure_at_two_fill_levels() {
    let water = NewtonianFluidParams::water(C_0);
    for level in [0.2_f64, 0.5] {
        for elevation in [0.0, 0.1, 0.2, 0.35, 0.5, 0.6] {
            let depth = (level - elevation).max(0.0);
            let density = tait_hydrostatic_density(depth, G, &water);
            let actual = tait_pressure(density, &water);
            let expected = static_pressure(depth);
            if depth == 0.0 {
                assert_eq!(actual, 0.0, "level={level} m, elevation={elevation} m");
            } else {
                assert!(
                    (actual - expected).abs() <= 1e-9,
                    "level={level} m, elevation={elevation} m: {actual} Pa, expected {expected} Pa"
                );
            }
        }
    }
}

#[test]
fn analytic_pressures_recover_static_density_over_depth() {
    let water = NewtonianFluidParams::water(C_0);
    for depth in [0.001, 0.01, 0.1, 0.25, 0.5, 1.0, 2.0] {
        let pressure = static_pressure(depth);
        assert!(pressure > 0.0);
        let actual = tait_density_from_pressure(pressure, &water);
        // Density follows from differentiating the integrated pressure: rho = (dp/dh)/g.
        let expected =
            RHO_0 * (1.0 + (GAMMA - 1.0) * G * depth / C_0.powi(2)).powf(1.0 / (GAMMA - 1.0));
        assert!(
            (actual - expected).abs() <= 1e-10,
            "depth={depth} m, pressure={pressure} Pa: {actual} kg/m³, expected {expected} kg/m³"
        );
    }
}
