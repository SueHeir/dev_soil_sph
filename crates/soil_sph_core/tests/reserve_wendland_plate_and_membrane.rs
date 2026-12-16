//! Mathematical crosschecks of the 2D Wendland kernel, not solver validation.

use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

fn gauss6(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    if a == b {
        return 0.0;
    }
    let mid = (a + b) / 2.0;
    let half = (b - a) / 2.0;
    let mut sum = 0.0;
    for (node, weight) in [
        (0.238_619_186_083_196_9, 0.467_913_934_572_691),
        (0.661_209_386_466_264_5, 0.360_761_573_048_138_6),
        (0.932_469_514_203_152, 0.171_324_492_379_170_4),
    ] {
        let offset = half * node;
        sum += weight * (f(mid - offset) + f(mid + offset));
    }
    half * sum
}

fn check(quantity: &str, r: f64, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 2e-12,
        "{quantity}({r}): got {actual}, expected {expected}, absolute error {error}"
    );
}

#[test]
fn clamped_unit_plate_deflection() {
    fn j(r: f64, f: fn(f64) -> f64) -> f64 {
        gauss6(0.0, r, |t| gauss6(0.0, t, |s| s * f(s)) / t)
    }

    fn j_pressure(r: f64) -> f64 {
        j(r, |s| PI * Kernel::Dim2.w(s, 0.5) / 7.0)
    }

    let b = |r| j(r, j_pressure);
    let edge = b(1.0);
    let d = gauss6(0.0, 1.0, |s| s * j_pressure(s));

    // Exact oracle: apply J[r^n] = r^(n+2)/(n+2)^2 twice to
    // P = 1 - 10r^2 + 20r^3 - 15r^4 + 4r^5, then clamp with d = B'(1).
    for (r, expected) in [(0.0, 5807.0 / 1016064.0), (0.5, 524651.0 / 185794560.0)] {
        let deflection = b(r) - edge + d * (1.0 - r * r) / 2.0;
        check("deflection", r, deflection, expected);
    }
}

#[test]
fn traction_free_unit_membrane_resultants() {
    let f = |t| {
        gauss6(0.0, t, |s| {
            let slope = PI * Kernel::Dim2.dw_dr(s, 0.5) / 7.0;
            s * slope * slope / 2.0
        })
    };

    // Exact oracle: expand S^2 = 400r^2*(1-r)^6. Each term c*r^n gives
    // F = c*r^(n+2)/(2(n+2)) and N = c*(1-r^n)/(2n(n+2)).
    for (r, expected_n, expected_t) in [
        (0.0, 5.0 / 3.0, 5.0 / 3.0),
        (0.5, 3635.0 / 10752.0, -1615.0 / 3584.0),
        (1.0, 0.0, -5.0 / 21.0),
    ] {
        let radial = gauss6(r, 1.0, |t| f(t) / t.powi(3));
        let hoop = if r == 0.0 {
            radial
        } else {
            radial - f(r) / (r * r)
        };
        check("N", r, radial, expected_n);
        check("T", r, hoop, expected_t);
    }
}
