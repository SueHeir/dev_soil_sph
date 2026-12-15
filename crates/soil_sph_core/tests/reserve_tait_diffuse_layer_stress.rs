use soil_sph_core::prelude::{tait_hydrostatic_density, tait_pressure, NewtonianFluidParams};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, LN_2};

fn species(rho_0: f64) -> NewtonianFluidParams {
    NewtonianFluidParams {
        rho_0,
        gamma: 1.0,
        c_0: 1.0,
        p_background: rho_0,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(1.0)
    }
}

#[track_caller]
fn assert_close(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error <= 2e-11,
        "expected {expected}, got {actual}, absolute error {error:e}"
    );
}

fn simpson_pair(end: f64, sample: impl Fn(f64) -> (f64, f64)) -> (f64, f64) {
    const PANELS: u32 = 1024;
    let h = end / f64::from(PANELS);
    let mut first = 0.0;
    let mut second = 0.0;
    for i in 0..=PANELS {
        let weight = match i {
            0 | PANELS => 1.0,
            _ if i % 2 == 0 => 2.0,
            _ => 4.0,
        };
        let (a, b) = sample(f64::from(i) * h);
        first += weight * a;
        second += weight * b;
    }
    (first * h / 3.0, second * h / 3.0)
}

#[test]
fn symmetric_planar_layer_stress_charge_and_adsorption() {
    let plus = species(0.5);
    let minus = species(0.125);
    let (charge, adsorption) = simpson_pair(LN_2, |x| {
        let q = (-x).exp() / 3.0;
        let psi = 4.0 * q.atanh();
        let field = 4.0 * q / (1.0 - q * q);
        let n_plus = tait_hydrostatic_density(psi, 1.0, &plus);
        let n_minus = tait_hydrostatic_density(2.0 * LN_2 - psi, 1.0, &minus);
        let pressure = tait_pressure(n_plus, &plus) + tait_pressure(n_minus, &minus);
        assert_close(pressure - field * field / 2.0, 1.0);
        (n_plus - n_minus, n_plus + n_minus - 1.0)
    });
    assert_close(charge, 57.0 / 70.0);
    assert_close(adsorption, 27.0 / 70.0);
}

#[test]
fn counterion_only_slit_stress_number_and_first_moment() {
    let ions = species(2.0);
    let (number, first_moment) = simpson_pair(FRAC_PI_4, |x| {
        let n = tait_hydrostatic_density(-2.0 * x.cos().ln(), 1.0, &ions);
        assert_close(tait_pressure(n, &ions) - 2.0 * x.tan().powi(2), 2.0);
        (n, x * n)
    });
    assert_close(number, 2.0);
    assert_close(first_moment, FRAC_PI_2 - LN_2);
}
