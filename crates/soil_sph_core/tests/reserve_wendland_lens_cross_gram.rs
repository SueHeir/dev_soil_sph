//! Spatial overlap of two distinct 3D Wendland supports at h = 1.
//! Independent references use P(r) = π W(r,1) =
//! 21/16 (1 - 5r²/2 + 5r³/2 - 15r⁴/16 + r⁵/8).
//! After including π and the volume element, the polynomials are
//! 2rs P(r)P(s)/d and (r²+s²-d²) P'(r)P'(s)/d. Integrating each monomial
//! first in s between the linear bounds, then in r, gives the fractions below.

use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

fn gauss_10(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    const PAIRS: [(f64, f64); 5] = [
        (0.148_874_338_981_631_22, 0.295_524_224_714_752_87),
        (0.433_395_394_129_247_2, 0.269_266_719_309_996_35),
        (0.679_409_568_299_024_4, 0.219_086_362_515_982_04),
        (0.865_063_366_688_984_5, 0.149_451_349_150_580_6),
        (0.973_906_528_517_171_7, 0.066_671_344_308_688_14),
    ];
    let mid = (a + b) * 0.5;
    let half = (b - a) * 0.5;
    let mut sum = 0.0;
    for (x, weight) in PAIRS {
        sum += weight * (f(mid - half * x) + f(mid + half * x));
    }
    half * sum
}

fn lens(d: f64, product: impl Fn(f64, f64) -> f64) -> f64 {
    let slice = |r: f64, lo, hi| gauss_10(lo, hi, |s| 2.0 * PI * r * s / d * product(r, s));
    match d {
        1.0 => {
            gauss_10(0.0, 1.0, |r| slice(r, 1.0 - r, 1.0 + r))
                + gauss_10(1.0, 2.0, |r| slice(r, r - 1.0, 2.0))
        }
        2.0 => gauss_10(0.0, 2.0, |r| slice(r, 2.0 - r, 2.0)),
        _ => panic!("unsupported separation {d}"),
    }
}

fn check(d: f64, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-12,
        "d={d}: got {actual}, expected {expected}, absolute error {error:e}"
    );
}

#[test]
fn kernel_cross_gram() {
    let k = Kernel::Dim3;
    for (d, expected) in [(1.0, 15_010_521.0 / 74_973_184.0), (2.0, 453.0 / 36_608.0)] {
        let overlap = lens(d, |r, s| k.w(r, 1.0) * k.w(s, 1.0));
        check(d, PI * overlap, expected);
    }
}

#[test]
fn gradient_cross_gram_changes_sign() {
    let k = Kernel::Dim3;
    for (d, expected) in [(1.0, 669_375.0 / 1_441_792.0), (2.0, -315.0 / 2816.0)] {
        let overlap = lens(d, |r, s| {
            let cosine = (r * r + s * s - d * d) / (2.0 * r * s);
            k.dw_dr(r, 1.0) * k.dw_dr(s, 1.0) * cosine
        });
        check(d, PI * overlap, expected);
    }
}
