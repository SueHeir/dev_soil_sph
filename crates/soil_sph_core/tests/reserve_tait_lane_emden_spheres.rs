//! Tait EOS identities on analytic Lane–Emden profiles in units with 4πG = 1.

use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_density_from_pressure, tait_dp_drho, tait_pressure, NewtonianFluidParams,
};
use std::f64::consts::PI;

fn polytrope(n: f64) -> NewtonianFluidParams {
    NewtonianFluidParams {
        rho_0: 1.0,
        gamma: 1.0 + 1.0 / n,
        p_background: 1.0 / (n + 1.0),
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water((1.0 / n).sqrt())
    }
}

fn simpson(radius: f64, f: impl Fn(f64) -> f64) -> f64 {
    const PANELS: u32 = 4096;
    let h = radius / f64::from(PANELS);
    let mut sum = f(0.0) + f(radius);
    for i in 1..PANELS {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * f(f64::from(i) * h);
    }
    sum * h / 3.0
}

fn check(quantity: &str, r: f64, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-10,
        "{quantity} at r={r}: got {actual}, expected {expected}, absolute error {error:e}"
    );
}

#[test]
fn n1_pressure_integral_and_local_balance() {
    let params = polytrope(1.0);
    let density = |r: f64| if r == 0.0 { 1.0 } else { r.sin() / r };
    let integral = simpson(PI, |r| r * r * tait_pressure(density(r), &params));
    check("pressure integral", PI, integral, PI / 4.0);

    for r in [0.25, 0.75, PI / 2.0, 2.5, 3.0] {
        let rho = density(r);
        let drho = (r.cos() - rho) / r;
        let mass = r.sin() - r * r.cos();
        check(
            "pressure gradient",
            r,
            tait_dp_drho(rho, &params) * drho,
            -rho * mass / (r * r),
        );
    }
}

#[test]
fn n5_inverse_density_mass_and_local_balance() {
    let params = polytrope(5.0);
    let theta = |r: f64| (1.0 + r * r / 3.0).sqrt().recip();
    let density = |r: f64| tait_density_from_pressure(theta(r).powi(6) / 6.0, &params);
    for radius in [1.0_f64, 2.0, 4.0] {
        let mass = simpson(radius, |r| r * r * density(r));
        check(
            "enclosed mass",
            radius,
            mass,
            radius.powi(3) * theta(radius).powi(3) / 3.0,
        );
    }

    for r in [0.25, 0.75, 1.5, 2.5, 3.75] {
        let t = theta(r);
        let rho = t.powi(5);
        let drho = -5.0 * r * t.powi(7) / 3.0;
        check(
            "pressure gradient",
            r,
            tait_dp_drho(density(r), &params) * drho,
            -rho * r * t.powi(3) / 3.0,
        );
    }
}
