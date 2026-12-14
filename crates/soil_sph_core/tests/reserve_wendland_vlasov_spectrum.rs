//! With W as an isotropic velocity density, the marginal derivative is
//! -2πv W(|v|). At unit plasma frequency, pairing ±v gives the integrals below.
//!
//! Independent oracle for the reference values: expand
//! P(t) = 21 t² (1-t/2)⁴ (2t+1) / 4 and divide by t²-z².
//! Integrate the quotient termwise on [0,2]. The remaining simple poles
//! r = ±z contribute P(r)/(2r) times [log(2-r) - log(-r)], using log
//! magnitudes for real principal values. Negate the sum for S and solve
//! Re S = k² for the two phase roots.

use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

const TOL: f64 = 2e-10;

fn simpson(f: impl Fn(f64) -> f64) -> f64 {
    const N: u32 = 4096;
    let h = 2.0 / f64::from(N);
    let mut sum = f(0.0) + f(2.0);
    for i in 1..N {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * f(f64::from(i) * h);
    }
    sum * h / 3.0
}

fn bisect(mut lo: f64, mut hi: f64, residual: impl Fn(f64) -> f64) -> f64 {
    let left = residual(lo);
    let right = residual(hi);
    assert!(
        left > 0.0 && right < 0.0,
        "endpoint residuals: {left}, {right}"
    );
    for _ in 0..55 {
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
fn single_population_phase_outside_support() {
    let c = bisect(2.01, 4.0, |c| {
        -4.0 * PI * simpson(|t| t * t * Kernel::Dim3.w(t, 1.0) / (t * t - c * c)) - 0.4_f64.powi(2)
    });
    assert!((c - 2.666_190_082_156_85).abs() < TOL, "c = {c}");
}

#[test]
fn equal_counterstreams_growing_phase_and_principal_value() {
    let a = 1.5;
    // Three-point Gauss–Legendre integrates the quartic W' exactly; W(2) = 0.
    let dw = |s| Kernel::Dim3.dw_dr(s, 1.0);
    let w = |t: f64| {
        let half = (2.0 - t) / 2.0;
        let mid = t + half;
        let d = half * 0.6_f64.sqrt();
        -half * (5.0 * (dw(mid - d) + dw(mid + d)) + 8.0 * dw(mid)) / 9.0
    };

    // The two shifted susceptibilities are conjugates at imaginary phase.
    let y = bisect(0.1, 1.5, |y| {
        -4.0 * PI
            * simpson(|t| {
                let x = t * t - a * a + y * y;
                t * t * w(t) * x / (x * x + 4.0 * a * a * y * y)
            })
            - 0.5_f64.powi(2)
    });
    assert!((y - 0.543_748_283_087_38).abs() < TOL, "y = {y}");

    let wa = w(a);
    let regular = simpson(|t| {
        if t == a {
            wa + a * dw(a) / 2.0
        } else {
            (t * t * w(t) - a * a * wa) / (t * t - a * a)
        }
    });
    let pv = -4.0 * PI * (regular + a * wa / 2.0 * ((2.0 - a) / (2.0 + a)).ln());
    assert!((pv - 0.801_566_842_100_878).abs() < TOL, "PV S(a) = {pv}");
}
