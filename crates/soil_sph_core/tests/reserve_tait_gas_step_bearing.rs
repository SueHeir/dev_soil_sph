//! In-memory Tait EOS diagnostics, not solver validation.

use soil_sph_core::soil_sph_constitutive::{
    tait_density_from_pressure, tait_dp_drho, tait_pressure, NewtonianFluidParams,
};

fn quadratic_gas() -> NewtonianFluidParams {
    NewtonianFluidParams {
        rho_0: 1.0,
        gamma: 2.0,
        p_background: 1.0,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(std::f64::consts::SQRT_2)
    }
}

fn positive(value: f64) {
    assert!(value.is_finite() && value > 0.0, "invalid state: {value}");
}

fn check(label: &str, actual: f64, expected: f64) {
    positive(actual);
    assert!(
        (actual - expected).abs() <= 1e-10,
        "{label}: got {actual}, expected {expected}"
    );
}

#[test]
fn rayleigh_step_pressure_and_excess_load() {
    const Q: f64 = 1.5;
    const STEPS: usize = 2048;
    let params = quadratic_gas();
    let (mut p, mut load) = (1.0, 0.0);

    // With p = rho², integrate dx = 2 h² rho²/(rho - Q/h) d_rho
    // and (rho² - 1) dx over 1 -> 1.1 -> 1 for the lengths and load.
    for (h, length, expected) in [
        (2.0_f64, 2.9541250647954604, 1.21),
        (1.0, 0.4941459809139441, 1.0),
    ] {
        let dx = length / STEPS as f64;
        let rates = |pressure: f64| {
            positive(pressure);
            let rho = tait_density_from_pressure(pressure, &params);
            positive(rho);
            ((h - Q / rho) / h.powi(3), pressure - 1.0)
        };
        for _ in 0..STEPS {
            let (k1, w1) = rates(p);
            let (k2, w2) = rates(p + dx * k1 / 2.0);
            let (k3, w3) = rates(p + dx * k2 / 2.0);
            let (k4, w4) = rates(p + dx * k3);
            p += dx * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0;
            load += dx * (w1 + 2.0 * w2 + 2.0 * w3 + w4) / 6.0;
            positive(p);
            positive(load);
        }
        check("segment end pressure", p, expected);
    }
    check("total excess load", load, 0.352_402_760_294_417_5);
}

#[test]
fn stationary_tapered_film_quarter_pressures() {
    const Q: f64 = -112.0 / 9.0;
    const STEPS: usize = 4096;
    let params = quadratic_gas();
    let dx = 1.0 / STEPS as f64;
    let mut rho = 1.0;
    let rate = |x: f64, density: f64| {
        positive(density);
        let dp = tait_dp_drho(density, &params);
        positive(dp);
        -Q / ((1.0 + x).powi(3) * density * dp)
    };
    for i in 0..STEPS {
        let x = i as f64 * dx;
        let k1 = rate(x, rho);
        let k2 = rate(x + dx / 2.0, rho + dx * k1 / 2.0);
        let k3 = rate(x + dx / 2.0, rho + dx * k2 / 2.0);
        let k4 = rate(x + dx, rho + dx * k3);
        rho += dx * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0;
        positive(rho);

        if (i + 1) % (STEPS / 4) == 0 {
            let h = 1.0 + x + dx;
            let expected = (1.0 - (3.0 * Q / 4.0) * (1.0 - h.powi(-2))).powf(2.0 / 3.0);
            check("quarter pressure", tait_pressure(rho, &params), expected);
        }
    }
    check("outlet pressure", tait_pressure(rho, &params), 4.0);
}
