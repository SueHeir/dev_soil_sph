use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

fn gauss4(r: f64, f: impl Fn(f64) -> f64) -> f64 {
    let half = 0.5 * r;
    let pair = |node: f64| f(half * (1.0 - node)) + f(half * (1.0 + node));
    half * (0.652_145_154_862_546_1 * pair(0.339_981_043_584_856_3)
        + 0.347_854_845_137_453_8 * pair(0.861_136_311_594_052_6))
}

fn k(r: f64) -> f64 {
    PI * Kernel::Dim2.w(r, 1.0)
}

fn mean_k(r: f64) -> f64 {
    2.0 * gauss4(r, |s| s * k(s)) / (r * r)
}

#[track_caller]
fn check(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-11,
        "got {actual}, expected {expected}, absolute error {error}"
    );
}

fn bisect(mut lo: f64, mut hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    let left = f(lo);
    let right = f(hi);
    assert!(
        left.is_finite() && right.is_finite() && left * right < 0.0,
        "invalid bracket: f({lo})={left}, f({hi})={right}"
    );
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        let value = f(mid);
        assert!(value.is_finite());
        if value * left > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let root = 0.5 * (lo + hi);
    check(f(root), 0.0);
    root
}

// Reference roots use B = 7/4 (1 - 5r²/4 + r³ - 5r⁴/16 + r⁵/28).
// For each term a r^n of B, 2k contributes (n+2)a r^n and the lens potential a r^(n+2)/(n+2).
#[test]
fn shear_axis_critical_radii_and_signed_cusps() {
    for (g, radius, cusp, eigenvalue) in [
        (
            0.125,
            0.728027512587861,
            -0.182006878146965,
            0.593638318403714,
        ),
        (
            -0.125,
            0.953966520974763,
            0.238491630243691,
            1.238421276453752,
        ),
    ] {
        let r = bisect(0.5, 1.2, |r| 1.0 + g - mean_k(r));
        let b = mean_k(r);
        check(r, radius);
        check(r * (1.0 - g - b), cusp);
        check(1.0 - g - 2.0 * k(r) + b, eigenvalue);
    }
}

#[test]
fn unsheared_images_signed_magnifications_and_fermat_potentials() {
    let source = 0.1;
    for (lo, hi, position, magnification, fermat) in [
        (
            -1.0,
            -0.5,
            -0.715267187686648,
            -10.3457104350904,
            -0.026361191766796,
        ),
        (
            -0.4,
            -0.01,
            -0.140561942164807,
            2.20063431567296,
            0.011842041426401,
        ),
        (
            0.8,
            1.5,
            0.936492935531215,
            8.59765203008286,
            -0.193162251495234,
        ),
    ] {
        let x = bisect(lo, hi, |x| x * (1.0 - mean_k(x.abs())) - source);
        let r = x.abs();
        let b = mean_k(r);
        check(x, position);
        check(1.0 / ((1.0 - b) * (1.0 - 2.0 * k(r) + b)), magnification);
        check(
            0.5 * (x - source).powi(2) - gauss4(r, |s| s * mean_k(s)),
            fermat,
        );
    }
}
