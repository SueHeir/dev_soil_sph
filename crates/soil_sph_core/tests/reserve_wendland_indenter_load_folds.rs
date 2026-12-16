//! Manufactured axisymmetric contact at unit reduced modulus, testing kernel math only.
//! Expanding f(r) = 1 - (1-r)^4 (1+4r) and integrating powers of sine gives
//! the independent oracle J'(a) = g(a) = 20a² - 15πa³ + 40a⁴ - 15πa⁵/4.
//! The reference values below follow from this polynomial and J(0) = 0.

use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::FRAC_PI_2;
use std::f64::consts::PI;

fn angular_simpson(integrand: impl Fn(f64) -> f64) -> f64 {
    const PANELS: usize = 1024;
    let dt = FRAC_PI_2 / PANELS as f64;
    let mut sum = integrand(0.0) + integrand(FRAC_PI_2);
    for i in 1..PANELS {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * integrand(i as f64 * dt);
    }
    sum * dt / 3.0
}

fn bisect(mut lo: f64, mut hi: f64, residual: impl Fn(f64) -> f64) -> f64 {
    let left = residual(lo);
    let right = residual(hi);
    assert!(left.is_finite() && right.is_finite());
    assert!(
        (left < 0.0 && right > 0.0) || (left > 0.0 && right < 0.0),
        "not bracketed: residuals {left}, {right}"
    );
    for _ in 0..55 {
        let mid = (lo + hi) / 2.0;
        let value = residual(mid);
        assert!(value.is_finite(), "nonfinite residual at {mid}");
        if value == 0.0 {
            return mid;
        }
        if value.is_sign_positive() == left.is_sign_positive() {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

#[test]
fn nonadhesive_radius_and_load_from_radial_derivative() {
    fn g(a: f64) -> f64 {
        a * angular_simpson(|t| -PI * Kernel::Dim2.dw_dr(a * t.sin(), 0.5) / 7.0)
    }

    let a = bisect(0.2, 0.4, |x| g(x) - 0.8);
    assert!((a - 0.29268534777024346).abs() <= 2e-11, "radius = {a}");

    // Three-point Gauss-Legendre integrates the quintic exactly on [0, a].
    let mid = a / 2.0;
    let offset = mid * (3.0_f64 / 5.0).sqrt();
    let integral = mid * (5.0 * (g(mid - offset) + g(mid + offset)) + 8.0 * g(mid)) / 9.0;
    let load = 2.0 * (0.8 * a - integral);
    assert!((load - 0.27500347267906244).abs() <= 2e-11, "load = {load}");
}

#[test]
fn adhesive_load_folds_from_kernel_values() {
    fn j(a: f64) -> f64 {
        a * angular_simpson(|t| {
            let s = t.sin();
            (1.0 - PI * Kernel::Dim2.w(a * s, 0.5) / 7.0) * s
        })
    }

    // F(a) = 2[a(J'(a) - sqrt(a)) - J(a)]; use F'(a)/sqrt(a) for a > 0.
    fn fold_residual(a: f64) -> f64 {
        const H: f64 = 0.01;
        let weights = [2.0, -27.0, 270.0, -490.0, 270.0, -27.0, 2.0];
        let curvature = weights
            .iter()
            .enumerate()
            .map(|(i, w)| w * j(a + (i as f64 - 3.0) * H))
            .sum::<f64>()
            / (180.0 * H * H);
        2.0 * a.sqrt() * curvature - 3.0
    }

    for (lo, hi, expected) in [
        (0.15, 0.23, 0.18351022517490806),
        (0.32, 0.45, 0.3674170797019637),
    ] {
        let a = bisect(lo, hi, fold_residual);
        assert!(
            (a - expected).abs() <= 2e-10,
            "fold radius = {a}, expected {expected}"
        );
    }
}
