//! EOS checks in test-local planar Young–Laplace balances, not capillary solver
//! validation. Depth h is positive downward; gravity and surface tension are unity.

use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_density_from_pressure, tait_hydrostatic_density, tait_pressure, NewtonianFluidParams,
};
use std::f64::consts::{FRAC_PI_3, FRAC_PI_6};

fn unit_water() -> NewtonianFluidParams {
    NewtonianFluidParams {
        rho_0: 1.0,
        gamma: 2.0,
        p_background: 0.0,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(1.0)
    }
}

fn check(label: &str, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-10,
        "{label}: got {actual}, expected {expected}, absolute error {error}"
    );
}

#[test]
fn isolated_wall_depth_from_hydrostatic_pressure() {
    let params = unit_water();
    let pressure = |h| tait_pressure(tait_hydrostatic_density(h, 1.0, &params), &params);
    let integrated_pressure = |depth: f64| {
        const PANELS: i32 = 64;
        let dh = depth / f64::from(PANELS);
        let mut sum = pressure(0.0) + pressure(depth);
        for i in 1..PANELS {
            let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
            sum += weight * pressure(f64::from(i) * dh);
        }
        sum * dh / 3.0
    };

    // Independently, rho = 1+h gives p = h+h²/2. The reference depths solve
    // F(H) = H²/2 + H³/6 = 1-cos(alpha).
    for (alpha, expected) in [
        (FRAC_PI_6, 0.4805751871002977),
        (FRAC_PI_3, 0.8793852415718166),
    ] {
        let target = 1.0 - alpha.cos();
        let (mut lo, mut hi) = (0.0, 2.0);
        for _ in 0..60 {
            let mid = (lo + hi) / 2.0;
            let integral = integrated_pressure(mid);
            assert!(integral.is_finite());
            if integral < target {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        check("wall depth", (lo + hi) / 2.0, expected);
    }
}

#[test]
fn symmetric_slit_wall_pressure_and_half_width_from_inverse_eos() {
    const STEPS: i32 = 4096;
    let params = unit_water();
    let rates = |theta: f64, p: f64| {
        let rho = tait_density_from_pressure(p, &params);
        (rho * theta.sin() / p, theta.cos() / p)
    };

    // Independent depth oracle: (center c, wall d) = (0.25, 0.75), (0.5, 1.25).
    // p(h) = h+h²/2, F(h) = h²/2+h³/6, C(h) = 1-F(h)+F(c).
    // Wall angle = acos(C(d)); half-width = integral from c to d of
    // C/sqrt(1-C²) dh, using h = c+u² to remove the center singularity.
    for (initial_p, wall_angle, expected_p, expected_width) in [
        (0.28125, 0.8199036272321694, 1.03125, 1.5423748333635936),
        (0.625, 1.531723885860022, 2.03125, 1.1069920346520081),
    ] {
        let dt = wall_angle / f64::from(STEPS);
        let (mut p, mut x) = (initial_p, 0.0);
        for i in 0..STEPS {
            let theta = f64::from(i) * dt;
            let half = dt / 2.0;
            let (p1, x1) = rates(theta, p);
            let (p2, x2) = rates(theta + half, p + half * p1);
            let (p3, x3) = rates(theta + half, p + half * p2);
            let (p4, x4) = rates(theta + dt, p + dt * p3);
            p += dt * (p1 + 2.0 * p2 + 2.0 * p3 + p4) / 6.0;
            x += dt * (x1 + 2.0 * x2 + 2.0 * x3 + x4) / 6.0;
        }
        check("wall pressure", p, expected_p);
        check("half-width", x, expected_width);
    }
}
