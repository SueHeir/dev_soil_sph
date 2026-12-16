use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_density_from_pressure, tait_dp_drho, NewtonianFluidParams,
};

fn fluid() -> NewtonianFluidParams {
    NewtonianFluidParams {
        rho_0: 1.0,
        gamma: 3.0,
        p_background: 0.0,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(1.0)
    }
}

fn assert_close(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-10,
        "actual={actual}, expected={expected}, absolute error={error}"
    );
}

#[test]
fn coupled_modes_have_signed_area_pressure_ratios() {
    let params = fluid();
    let rho = tait_density_from_pressure(7.0 / 3.0, &params);
    let c = tait_dp_drho(rho, &params);
    let stiffness = 11.0 / 3.0;
    let determinant = |x: f64| (1.0 - x / c) * (stiffness - x) - rho * x;

    for (mut lo, mut hi, expected_x, expected_ratio) in [
        (0.0, 2.0, 1.0, 3.0 / 8.0),
        (4.0, 16.0, 44.0 / 3.0, -1.0 / 11.0),
    ] {
        let left = determinant(lo);
        let right = determinant(hi);
        assert!(left.is_finite() && right.is_finite() && left * right < 0.0);
        for _ in 0..60 {
            let mid = (lo + hi) / 2.0;
            let value = determinant(mid);
            assert!(value.is_finite());
            if value == 0.0 {
                lo = mid;
                hi = mid;
                break;
            }
            if value.is_sign_positive() == left.is_sign_positive() {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let x = (lo + hi) / 2.0;
        assert_close(x, expected_x);
        assert_close(1.0 / (stiffness - x), expected_ratio);
    }
}

#[test]
fn quasistatic_and_rigid_tube_simple_wave_velocity_changes() {
    let params = fluid();
    let integrate = |speed: fn(f64, f64, f64) -> f64| {
        const PANELS: usize = 8192;
        let dp = (7.0 / 3.0) / PANELS as f64;
        let mut sum = 0.0;
        for i in 0..=PANELS {
            let p = i as f64 * dp;
            let rho = tait_density_from_pressure(p, &params);
            let c = tait_dp_drho(rho, &params);
            let a = speed(p, rho, c);
            let weight = match i {
                0 | PANELS => 1.0,
                _ if i % 2 == 0 => 2.0,
                _ => 4.0,
            };
            sum += weight / (rho * a);
        }
        sum * dp / 3.0
    };

    let elastic = integrate(|p, rho, c| (1.0 / c + rho / (1.0 + 3.0 * p)).sqrt().recip());
    let rigid = integrate(|_, _, c| c.sqrt());
    assert_close(elastic, 2.0_f64.sqrt());
    assert_close(rigid, 1.0);
}
