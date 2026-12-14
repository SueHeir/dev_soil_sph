use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_density_from_pressure, tait_dp_drho, NewtonianFluidParams,
};
use std::f64::consts::{FRAC_1_SQRT_2, PI};

#[track_caller]
fn assert_close(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-10,
        "expected {expected}, got {actual}, absolute error {error:e}"
    );
}

#[test]
fn gamma_three_trap_cosine_modes() {
    let params = NewtonianFluidParams {
        rho_0: 1.0,
        gamma: 3.0,
        p_background: 1.0 / 3.0,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(1.0)
    };
    let dt = PI / 1024.0;
    for n in [2.0, 5.0] {
        let mut numerator = 0.0;
        let mut denominator = 0.0;
        for i in 0..1024 {
            let t = (f64::from(i) + 0.5) * dt;
            let rho = t.sin();
            let dx = rho * dt; // x = cos(t), so |dx/dt| = rho.
            let c2 = tait_dp_drho(rho, &params);
            let f = (n * t).cos();
            let df_dx = n * (n * t).sin() / rho;
            numerator += rho * df_dx.powi(2) * dx;
            denominator += (rho / c2) * f.powi(2) * dx;
        }
        assert_close(numerator, n * n * PI / 2.0);
        assert_close(denominator, PI / 2.0);
        assert_close(numerator / denominator, n * n);
    }
}

#[test]
fn gamma_two_trap_legendre_cubic() {
    let params = NewtonianFluidParams {
        rho_0: 1.0,
        gamma: 2.0,
        p_background: 0.25,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(FRAC_1_SQRT_2)
    };
    let mut numerator = 0.0;
    let mut denominator = 0.0;
    for sign in [-1.0, 1.0] {
        let node = ((3.0 + sign * 2.0 * (6.0_f64 / 5.0).sqrt()) / 7.0).sqrt();
        let weight = (18.0 - sign * 30.0_f64.sqrt()) / 36.0;
        for x in [-node, node] {
            let pressure = (1.0 - x * x).powi(2) / 4.0;
            let rho = tait_density_from_pressure(pressure, &params);
            let c2 = tait_dp_drho(rho, &params);
            let f = (5.0 * x.powi(3) - 3.0 * x) / 2.0;
            let df_dx = (15.0 * x * x - 3.0) / 2.0;
            numerator += weight * rho * df_dx.powi(2);
            denominator += weight * (rho / c2) * f.powi(2);
        }
    }
    assert_close(numerator, 24.0 / 7.0);
    assert_close(denominator, 4.0 / 7.0);
    assert_close(numerator / denominator, 6.0);
}
