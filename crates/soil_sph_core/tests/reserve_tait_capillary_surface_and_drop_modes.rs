use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_density_from_pressure, tait_dp_drho, tait_pressure, NewtonianFluidParams,
};
use std::f64::consts::PI;

fn liquid() -> NewtonianFluidParams {
    let mut params = NewtonianFluidParams::water(1.0);
    params.rho_0 = 1.0;
    params.gamma = 3.0;
    params.p_background = 100.0;
    params.clamp_negative_pressure = false;
    params
}

fn assert_close(actual: f64, expected: f64) {
    assert!(
        actual.is_finite() && (actual - expected).abs() <= 1e-11,
        "expected {expected}, got {actual}"
    );
}

fn bisect(mut lo: f64, mut hi: f64, residual: impl Fn(f64) -> f64) -> f64 {
    let left = residual(lo);
    let right = residual(hi);
    assert!(left.is_finite() && right.is_finite());
    assert!(
        (left < 0.0 && right > 0.0) || (left > 0.0 && right < 0.0),
        "endpoint residuals: {left}, {right}"
    );

    for _ in 0..60 {
        let mid = lo + (hi - lo) * 0.5;
        let value = residual(mid);
        assert!(value.is_finite());
        if value == 0.0 {
            return mid;
        }
        if value.is_sign_positive() == left.is_sign_positive() {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo + (hi - lo) * 0.5
}

#[test]
fn deep_liquid_capillary_surface_mode() {
    let params = liquid();
    let rho = tait_density_from_pressure(100.0 + 7.0 / 3.0, &params);
    assert_close(rho, 2.0);
    let c_squared = tait_dp_drho(rho, &params);
    assert_close(c_squared, 4.0);
    let sigma = 12.0;
    let k = 1.0;
    let decay = |omega: f64| (k * k - omega * omega / c_squared).sqrt();
    let omega = bisect(1.0, 1.99, |w| w * w - (sigma / rho) * k * k * decay(w));
    let q = decay(omega);
    assert_close(omega, 3.0_f64.sqrt());
    assert_close(q, 0.5);

    let df_dk = -(sigma / rho) * (2.0 * k * q + k * k * k / q);
    let df_domega = 2.0 * omega + (sigma / rho) * k * k * omega / (c_squared * q);
    assert!(df_dk.is_finite() && df_domega.is_finite());
    assert_close(-df_dk / df_domega, 18.0 / (5.0 * 3.0_f64.sqrt()));
}

#[test]
fn unit_drop_radial_acoustic_mode() {
    let params = liquid();
    let rho = 2.0;
    let sigma = PI * PI;
    let c_squared = tait_dp_drho(rho, &params);
    assert_close(c_squared, 4.0);
    let exterior_pressure = tait_pressure(rho, &params) - 2.0 * sigma;
    assert_close(exterior_pressure, 100.0 + 7.0 / 3.0 - 2.0 * PI * PI);

    let x = bisect(1.0, 2.0, |x| {
        let j0 = x.sin() / x;
        let j1 = x.sin() / (x * x) - x.cos() / x;
        j0 - 2.0 * sigma / (rho * c_squared) * j1 / x
    });
    assert_close(x, PI / 2.0);
    assert_close(x * c_squared.sqrt(), PI);
}
