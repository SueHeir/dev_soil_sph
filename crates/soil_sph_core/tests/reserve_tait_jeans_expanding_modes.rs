//! Linear Jeans perturbation crosscheck of the Tait EOS, not solver validation.

use soil_sph_core::prelude::{tait_dp_drho, NewtonianFluidParams};

fn check_mode(gamma: f64, k: f64, (mut d, mut v): (f64, f64), exact: impl Fn(f64) -> (f64, f64)) {
    let mut params = NewtonianFluidParams::water(1.0);
    params.c_0 = 1.0;
    params.rho_0 = 1.0;
    params.gamma = gamma;
    params.clamp_negative_pressure = false;

    let rhs = |t: f64, d: f64, v: f64| {
        let pressure = k * k * tait_dp_drho(t.powi(-2), &params) / t.powf(4.0 / 3.0);
        (
            v,
            -4.0 * v / (3.0 * t) + (2.0 / (3.0 * t * t) - pressure) * d,
        )
    };

    let h = 1.0 / 1024.0;
    let mut t = 1.0;
    for target in [2.0, 4.0, 8.0] {
        while t < target {
            let (d1, v1) = rhs(t, d, v);
            let (d2, v2) = rhs(t + h / 2.0, d + h * d1 / 2.0, v + h * v1 / 2.0);
            let (d3, v3) = rhs(t + h / 2.0, d + h * d2 / 2.0, v + h * v2 / 2.0);
            let (d4, v4) = rhs(t + h, d + h * d3, v + h * v3);
            d += h * (d1 + 2.0 * d2 + 2.0 * d3 + d4) / 6.0;
            v += h * (v1 + 2.0 * v2 + 2.0 * v3 + v4) / 6.0;
            t += h;
        }

        let (expected_d, expected_v) = exact(target);
        for (name, error) in [
            ("D", (d - expected_d).abs()),
            ("D'", (v - expected_v).abs()),
        ] {
            assert!(
                error.is_finite() && error <= 1e-11,
                "{name} at t={target}: absolute error {error:e}"
            );
        }
    }
}

#[test]
fn gamma_four_thirds_power_law() {
    check_mode(4.0 / 3.0, 2.0 / 3.0, (1.0, 1.0 / 3.0), |t| {
        (t.cbrt(), t.powf(-2.0 / 3.0) / 3.0)
    });
}

#[test]
fn gamma_five_thirds_trigonometric_mode() {
    fn f(z: f64) -> f64 {
        (3.0 / z.powi(2) - 1.0) * z.sin() - 3.0 * z.cos() / z
    }

    fn df(z: f64) -> f64 {
        (3.0 / z - 6.0 / z.powi(3)) * z.sin() + (6.0 / z.powi(2) - 1.0) * z.cos()
    }

    check_mode(5.0 / 3.0, 1.0, (f(3.0), -df(3.0)), |t| {
        let z = 3.0 / t.cbrt();
        (f(z), -t.powf(-4.0 / 3.0) * df(z))
    });
}
