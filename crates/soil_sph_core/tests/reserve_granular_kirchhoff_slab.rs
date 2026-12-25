use soil_sph_core::soil_sph_constitutive::{kt_conductivity, kt_cooling_rate, MaterialParams};
use std::f64::consts::PI;

const RHO: f64 = 1.0;

fn material(restitution: f64) -> MaterialParams {
    MaterialParams {
        rho_s: 2.0,
        d: 0.5,
        restitution,
        ..MaterialParams::glass_beads_v0()
    }
}

fn flux(u: f64, du_dx: f64, mat: &MaterialParams) -> f64 {
    let t = u.powf(2.0 / 3.0);
    -kt_conductivity(RHO, t, mat) * (2.0 / 3.0) * du_dx / u.cbrt()
}

fn check_flux(x: f64, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-10,
        "x={x}: actual={actual}, expected={expected}, absolute error={error}"
    );
}

#[test]
fn elastic_linear_u_has_constant_flux() {
    let mat = material(1.0);
    let k = 6.0 / PI.sqrt() + 150.0 * PI.sqrt() * 8.2_f64.powi(2) / (384.0 * 12.0);

    for x in [0.0, 0.25, 0.5, 0.75, 1.0] {
        check_flux(x, flux(1.0 + 7.0 * x, 7.0, &mat), -14.0 * k / 3.0);
    }
}

#[test]
fn inelastic_cosh_u_flux_change_balances_cooling() {
    const PANELS: i32 = 512;
    let mat = material(0.0);
    let k = 3.0 / PI.sqrt() + 150.0 * PI.sqrt() * 4.6_f64.powi(2) / (384.0 * 6.0);
    let a = 48.0 / PI.sqrt();
    let lambda = (9.0 * a / (4.0 * k)).sqrt();
    let u = |x: f64| (lambda * x).cosh();
    let q = |x: f64| flux(u(x), lambda * (lambda * x).sinh(), &mat);
    let cooling = |x: f64| 1.5 * kt_cooling_rate(RHO, u(x).powf(2.0 / 3.0), &mat);

    for b in [0.125, 0.25] {
        let change = q(b) - q(0.0);
        check_flux(b, change, -1.5 * a * (lambda * b).sinh() / lambda);

        let h = b / f64::from(PANELS);
        let mut sum = cooling(0.0) + cooling(b);
        for i in 1..PANELS {
            let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
            sum += weight * cooling(f64::from(i) * h);
        }
        check_flux(b, change, h * sum / 3.0);
    }
}
