//! Manufactured absorption diagnostics only, not solver validation.
//!
//! Independent references use P(x) = (1-|x|)^4 (1+4|x|) for |x| <= 1 and
//! zero elsewhere. Expand 1-exp(-tau) through degree 60 in tau and integrate
//! each polynomial piece exactly, also weighting by x for the first moment.
//! Since 0 <= tau <= 6, the pointwise remainder is at most 6^61/61!.

use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

const TOL: f64 = 2e-11;

fn profile(x: f64) -> f64 {
    PI * Kernel::Dim2.w(x.abs(), 0.5) / 7.0
}

fn simpson(left: f64, right: f64, f: impl Fn(f64) -> f64) -> f64 {
    const PANELS: u32 = 2048;
    let step = (right - left) / f64::from(PANELS);
    let mut sum = f(left) + f(right);
    for i in 1..PANELS {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * f(left + f64::from(i) * step);
    }
    sum * step / 3.0
}

fn check(label: &str, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= TOL,
        "{label}: got {actual}, expected {expected}, absolute error {error:e}"
    );
}

#[test]
fn isolated_doublet_saturates_below_thin_ratio() {
    let width = |a: f64| 2.0 * simpson(0.0, 1.0, |x| -(-a * profile(x)).exp_m1());
    let weak = width(3.0);
    let strong = width(6.0);
    let ratio = strong / weak;

    check("W(3)", weak, 0.900_534_057_020_854_3);
    check("W(6)", strong, 1.120_266_670_192_479_7);
    check("doublet ratio", ratio, 1.244_002_557_658_446);
    assert!(ratio < 2.0);
}

#[test]
fn blended_components_shift_centroid_from_thin_limit() {
    let absorption = |x: f64| -(-4.0 * profile(x) - 2.0 * profile(x - 0.75)).exp_m1();
    let breaks = [-1.0, -0.25, 0.0, 0.75, 1.0, 1.75];
    let mut area = 0.0;
    let mut moment = 0.0;
    for interval in breaks.windows(2) {
        area += simpson(interval[0], interval[1], absorption);
        moment += simpson(interval[0], interval[1], |x| x * absorption(x));
    }
    check("blend area", area, 1.559_002_608_717_594);
    let centroid = moment / area;
    check("blend centroid", centroid, 0.311_004_632_781_716_5);
    assert!((centroid - 0.25).abs() > TOL);
}
