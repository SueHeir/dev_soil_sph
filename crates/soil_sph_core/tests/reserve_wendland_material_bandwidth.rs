use soil_sph_core::soil_sph_kernel::Kernel::Dim2;
use std::f64::consts::PI;

const A: f64 = 7.0 / (4.0 * PI);
const STEP: f64 = 1.0 / 1024.0;

fn density(a: f64, b: f64, h: f64) -> f64 {
    Dim2.w_zero(h) + 2.0 * Dim2.w(a, h) + 2.0 * Dim2.w(b, h)
}

fn bandwidth(a: f64, b: f64) -> f64 {
    let residual = |h: f64| h * h * density(a, b, h) / A - 45.0 / 32.0;
    let (mut lo, mut hi) = (0.9, 1.1);
    assert!(
        residual(lo) < 0.0 && residual(hi) > 0.0,
        "unbracketed root for a={a}, b={b}"
    );
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        let value = residual(mid);
        assert!(value.is_finite());
        if value < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

fn slope([m2, m1, _, p1, p2]: [f64; 5]) -> f64 {
    (8.0 * (p1 - m1) - (p2 - m2)) / (12.0 * STEP)
}

#[track_caller]
fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        actual.is_finite() && (actual - expected).abs() <= tolerance,
        "got {actual}, expected {expected} within {tolerance:e}"
    );
}

#[test]
fn axial_stretch_density_response() {
    let (a, b) = (1.0, 1.5);
    let h = bandwidth(a, b);
    close(h, 1.0, 1e-12);
    let omega = -(a * Dim2.dw_dr(a, h) + b * Dim2.dw_dr(b, h)) / density(a, b, h);
    close(omega, 41.0 / 72.0, 1e-12);

    let log_rho = [-2.0, -1.0, 0.0, 1.0, 2.0].map(|i| {
        let a = (i * STEP).exp();
        density(a, b, bandwidth(a, b)).ln()
    });
    close(slope(log_rho), -64.0 / 41.0, 1e-9);
}

#[test]
fn area_preserving_stretch_bandwidth_response() {
    let log_h = [-2.0, -1.0, 0.0, 1.0, 2.0].map(|i| {
        let t = i * STEP;
        bandwidth(t.exp(), 1.5 * (-t).exp()).ln()
    });
    let [m2, m1, center, p1, p2] = log_h;
    let curvature = (16.0 * (p1 + m1) - (p2 + m2) - 30.0 * center) / (12.0 * STEP * STEP);

    // For u = ln h, the two log-radius rates are 1-u' and -1-u'.
    // The normalized kernel's log-radius derivatives, scaled by 256,
    // are (-160, -45) and (160, 315). Their first weighted sum vanishes.
    let expected_slope = (160.0 - 45.0) / 205.0;
    let expected_curvature = -(160.0 * 18.0 * 18.0 + 315.0 * 64.0 * 64.0) / (205.0 * 41.0 * 41.0);
    close(slope(log_h), expected_slope, 1e-9);
    close(curvature, expected_curvature, 1e-8);
}
