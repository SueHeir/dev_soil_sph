use soil_sph_core::prelude::{
    tait_density_from_pressure, tait_dp_drho, tait_pressure, NewtonianFluidParams,
};
use std::f64::consts::FRAC_PI_6;

fn fluid(gamma: f64) -> NewtonianFluidParams {
    NewtonianFluidParams {
        rho_0: 1.0,
        gamma,
        p_background: 1.0 / gamma,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(1.0)
    }
}

fn check(actual: f64, expected: f64) {
    assert!(
        actual.is_finite() && (actual - expected).abs() <= 1e-11,
        "expected {expected}, got {actual}"
    );
}

#[test]
fn gamma_three_nozzle_wall_thrust_matches_momentum_flux_change() {
    let params = fluid(3.0);
    let density = |x: f64| (1.0 - x.sin()).sqrt();
    let speed = |x: f64| (1.0 + x.sin()).sqrt();
    for (x, expected) in [(-FRAC_PI_6, -1.0), (0.0, 0.0), (FRAC_PI_6, 1.0)] {
        check(
            speed(x).powi(2) - tait_dp_drho(density(x), &params),
            expected,
        );
    }

    const PANELS: usize = 1024;
    let h = 2.0 * FRAC_PI_6 / PANELS as f64;
    let mut sum = 0.0;
    for i in 0..=PANELS {
        let x = -FRAC_PI_6 + i as f64 * h;
        let weight = match i {
            0 | PANELS => 1.0,
            _ if i % 2 == 0 => 2.0,
            _ => 4.0,
        };
        let p = tait_pressure(density(x), &params);
        assert!(p.is_finite(), "nonfinite pressure at x={x}");
        sum += weight * p * x.sin() / x.cos().powi(2);
    }
    let thrust = h * sum / 3.0;
    let flux = |x: f64| speed(x) + density(x).powi(3) / (3.0 * x.cos());
    check(thrust, flux(FRAC_PI_6) - flux(-FRAC_PI_6));
    check(thrust, -0.05338592749355198);
}

fn bisect(mut lo: f64, mut hi: f64, residual: impl Fn(f64) -> f64) -> f64 {
    let left = residual(lo);
    let right = residual(hi);
    assert!(
        lo < hi && left.is_finite() && right.is_finite() && left * right < 0.0,
        "invalid bracket [{lo}, {hi}]: residuals {left}, {right}"
    );
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        let value = residual(mid);
        assert!(value.is_finite(), "nonfinite residual at p={mid}");
        if value.is_sign_positive() == left.is_sign_positive() {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let p = (lo + hi) / 2.0;
    check(residual(p), 0.0);
    p
}

#[test]
fn gamma_two_sonic_capacity_and_both_half_squared_capacity_branches() {
    let params = fluid(2.0);
    let state = |p: f64| {
        let r = tait_density_from_pressure(p, &params);
        let v2 = 2.0 * (1.0 - r);
        assert!(r.is_finite() && v2.is_finite(), "invalid state at p={p}");
        (r, v2)
    };
    let capacity_squared = |p: f64| {
        let (r, v2) = state(p);
        r * r * v2
    };
    let critical = bisect(0.01, 0.49, |p| {
        let (r, v2) = state(p);
        v2 - tait_dp_drho(r, &params)
    });
    check(critical, 2.0 / 9.0);
    check(capacity_squared(critical), 8.0 / 27.0);

    let residual = |p| capacity_squared(p) - 4.0 / 27.0;
    check(bisect(0.01, critical, residual), 1.0 / 18.0);
    check(
        bisect(critical, 0.49, residual),
        (1.0 + 3.0_f64.sqrt()).powi(2) / 18.0,
    );
}
