use soil_sph_core::soil_sph_constitutive::{
    kt_cooling_rate, kt_production_rate, kt_shear_viscosity, MaterialParams,
};
use std::f64::consts::PI;

const STEPS: usize = 2048;
const TOL: f64 = 2e-11;

fn integrate(mut t: f64, check_step: impl Fn(f64, f64)) -> (f64, f64) {
    let params = MaterialParams {
        rho_s: 2.0,
        d: 1.0,
        restitution: 0.5,
        ..MaterialParams::glass_beads_v0()
    };
    let rho = 1.0;
    let a = 18.0 / PI.sqrt();
    let e = 3.6 / PI.sqrt() + (529.0 / 1080.0) * PI.sqrt();
    let mut l = [0.0; 9];
    l[1] = (3.0 * a / (2.0 * e)).sqrt();

    let rates = |temp| {
        let production = kt_production_rate(rho, temp, &l, &params);
        let cooling = kt_cooling_rate(rho, temp, &params);
        (
            2.0 / a * (production + cooling),
            kt_shear_viscosity(rho, temp, &params) / e,
        )
    };

    let h = 1.0 / STEPS as f64;
    let mut j = 0.0;
    for _ in 0..STEPS {
        let (k1, q1) = rates(t);
        let (k2, q2) = rates(t + 0.5 * h * k1);
        let (k3, q3) = rates(t + 0.5 * h * k2);
        let (k4, q4) = rates(t + h * k3);
        let next = t + h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        j += h / 6.0 * (q1 + 2.0 * q2 + 2.0 * q3 + q4);
        check_step(t, next);
        t = next;
    }
    (t, j)
}

#[test]
fn cold_start_heats_to_riccati_endpoint() {
    let (t, _) = integrate(1.0 / 16.0, |prev, next| {
        assert!(prev < next && next < 1.0, "T: {prev} -> {next}");
    });
    let u = 1.0_f64.tanh();
    let expected = ((0.25 + u) / (1.0 + u / 4.0)).powi(2);
    assert!((t - expected).abs() <= TOL, "T={t}, expected {expected}");
}

#[test]
fn hot_start_cools_with_exact_viscosity_integral() {
    let (_, j) = integrate(4.0, |prev, next| {
        assert!(prev > next && next > 1.0, "T: {prev} -> {next}");
    });
    let expected = (1.0_f64.cosh() + 2.0 * 1.0_f64.sinh()).ln();
    assert!((j - expected).abs() <= TOL, "J={j}, expected {expected}");
}
