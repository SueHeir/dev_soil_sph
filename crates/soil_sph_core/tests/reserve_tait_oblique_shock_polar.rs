//! EOS polar only, not solver validation. For upstream density 1 and speed 3,
//! the barotropic jump conditions with p = r³/3 give the independent oracle
//! T² = (r³-1)(r-1)(27-r³-r²-r)/(r*(28-r³)²).
//! Its T² = 1/16 roots and stationary point supply the reference values.

use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_density_from_pressure, tait_dp_drho, tait_pressure, NewtonianFluidParams,
};

fn fluid() -> NewtonianFluidParams {
    NewtonianFluidParams {
        rho_0: 1.0,
        gamma: 3.0,
        p_background: 1.0 / 3.0,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(1.0)
    }
}

fn check(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-11,
        "expected {expected}, got {actual}, error {error}"
    );
}

fn bisect(mut lo: f64, mut hi: f64, residual: impl Fn(f64) -> f64) -> f64 {
    let left = residual(lo);
    let right = residual(hi);
    assert!(left.is_finite() && left > 0.0, "residual at {lo}: {left}");
    assert!(
        right.is_finite() && right < 0.0,
        "residual at {hi}: {right}"
    );
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        let value = residual(mid);
        assert!(value.is_finite(), "nonfinite residual at {mid}");
        if value > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

#[test]
fn compression_branches_at_quarter_turn_tangent() {
    let params = fluid();
    let upstream = tait_pressure(1.0, &params);
    let polar = |r: f64| {
        let z = tait_pressure(r, &params) - upstream;
        let s = 1.0 - 1.0 / r;
        let normal_sq = z / s;
        let tangent = s * (normal_sq * (9.0 - normal_sq)).sqrt() / (9.0 - z);
        (tangent, normal_sq)
    };

    let weak = bisect(1.1, 2.0, |r| 0.25 - polar(r).0);
    let strong = bisect(2.0, 2.575, |r| polar(r).0 - 0.25);
    for (r, expected_r, expected_mach_sq) in [
        (weak, 1.7565904226635602, 2.167429076911474),
        (strong, 2.5732647145239502, 0.23798328605710556),
    ] {
        check(r, expected_r);
        let (tangent, normal_sq) = polar(r);
        check(tangent, 0.25);
        let mach_sq = (9.0 - normal_sq + normal_sq / r.powi(2)) / params.sound_speed_at(r).powi(2);
        check(mach_sq, expected_mach_sq);
    }
}

#[test]
fn pressure_fold_of_oblique_shock_polar() {
    let params = fluid();
    let log_slope = |p: f64| {
        let r = tait_density_from_pressure(p, &params);
        let z = p - 1.0 / 3.0;
        let s = 1.0 - 1.0 / r;
        let u = 1.0 / (r.powi(2) * tait_dp_drho(r, &params));
        1.0 / z + u / s - (1.0 / s - z * u / s.powi(2)) / (9.0 - z / s) + 2.0 / (9.0 - z)
    };
    let p = bisect(8.0 / 3.0, 125.0 / 24.0, log_slope);
    check(p, 4.4405380152946154);
    check(log_slope(p), 0.0);

    let r = tait_density_from_pressure(p, &params);
    let z = p - 1.0 / 3.0;
    let s = 1.0 - 1.0 / r;
    check(
        (z * s * (9.0 - z / s)).sqrt() / (9.0 - z),
        0.43367869802583564,
    );
}
