//! Mathematical checks of the normalized 3D kernel as a radial well.
//! Independent references use 300 terms of u = sum_n a_n r^n at high
//! precision, not an f64 series. With p = [16, 0, -40, 40, -15, 2]/16,
//! a_0 = 0, a_1 = 1, and negative indices zero, the recurrence is
//! n(n-1) a_n = k^2 a_(n-2) - g sum_j p_j a_(n-2-j).
//! The series and its derivative at r = 2 give the two matching conditions.

use soil_sph_core::soil_sph_kernel::Kernel::Dim3;
use std::f64::consts::PI;

const A: f64 = 21.0 / (16.0 * PI);

fn shoot(g: f64, k: f64, potential: impl Fn(f64) -> f64) -> (f64, f64) {
    const STEPS: usize = 2048;
    let h = 2.0 / STEPS as f64;
    let rhs = |r, u, v| (v, (k * k - g * potential(r)) * u);
    let (mut u, mut v) = (0.0, 1.0);
    for i in 0..STEPS {
        let r = i as f64 * h;
        let (u1, v1) = rhs(r, u, v);
        let (u2, v2) = rhs(r + h / 2.0, u + h * u1 / 2.0, v + h * v1 / 2.0);
        let (u3, v3) = rhs(r + h / 2.0, u + h * u2 / 2.0, v + h * v2 / 2.0);
        let (u4, v4) = rhs(r + h, u + h * u3, v + h * v3);
        u += h * (u1 + 2.0 * u2 + 2.0 * u3 + u4) / 6.0;
        v += h * (v1 + 2.0 * v2 + 2.0 * v3 + v4) / 6.0;
    }
    (u, v)
}

fn bisect(mut lo: f64, mut hi: f64, residual: impl Fn(f64) -> f64) -> f64 {
    let left = residual(lo);
    let right = residual(hi);
    assert!(
        left.is_finite() && right.is_finite() && left * right < 0.0,
        "endpoint residuals: {left}, {right}"
    );
    for _ in 0..55 {
        let mid = (lo + hi) / 2.0;
        let value = residual(mid);
        assert!(value.is_finite(), "nonfinite residual at {mid}");
        if value * left > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

fn check(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 2e-11,
        "got {actual}, expected {expected}, error {error:e}"
    );
}

#[test]
fn kernel_value_zero_energy_threshold() {
    let boundary = |g| shoot(g, 0.0, |r| Dim3.w(r, 1.0) / A);
    let g = bisect(4.0, 5.0, |g| boundary(g).1);
    check(g, 4.672158906200309);
    check(boundary(g).0, 0.595672207088960);
}

fn well_from_derivative(r: f64) -> f64 {
    // Three-point Gauss-Legendre integrates the quartic derivative exactly on [r, 2].
    let half = (2.0 - r) / 2.0;
    let mid = r + half;
    let offset = half * (3.0_f64 / 5.0).sqrt();
    let dw = |s| Dim3.dw_dr(s, 1.0);
    -half * (5.0 * dw(mid - offset) + 8.0 * dw(mid) + 5.0 * dw(mid + offset)) / (9.0 * A)
}

#[test]
fn kernel_derivative_decaying_exterior_match() {
    let boundary = |k| shoot(10.0, k, well_from_derivative);
    let k = bisect(1.0, 2.0, |k| {
        let (u, v) = boundary(k);
        v + k * u
    });
    check(k, 1.056751983744535);
    check(boundary(k).0, 0.120324024166282);
}
