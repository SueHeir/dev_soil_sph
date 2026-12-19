//! Unit-diffusivity capture in the dimensionless potential U(r) = g W(r, 1).
use soil_sph_core::soil_sph_kernel::Kernel::Dim3;

const ABSORBER: f64 = 0.5;
const OUTER: f64 = 2.0;

fn check(g: f64, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-10,
        "g={g}: got {actual}, expected {expected}, absolute error {error}"
    );
}

#[test]
fn infinite_bath_rate_over_four_pi() {
    const PANELS: u32 = 8192;
    let dr = (OUTER - ABSORBER) / f64::from(PANELS);
    for (g, expected) in [(-4.0, 0.6941265796046843), (4.0, 0.31214331625404074)] {
        let integrand = |r: f64| (g * Dim3.w(r, 1.0)).exp() / (r * r);
        let mut sum = integrand(ABSORBER) + integrand(OUTER);
        for i in 1..PANELS {
            let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
            sum += weight * integrand(ABSORBER + f64::from(i) * dr);
        }
        // Outside support U = 0, so the remaining resistance is exactly 1/OUTER.
        let resistance = sum * dr / 3.0 + 1.0 / OUTER;
        check(g, resistance.recip(), expected);
    }
}

/// The integrating factor r² exp(-U(r)) gives the reference time
/// ∫₀.₅² exp(U(r))/r² [∫ᵣ² s² exp(-U(s)) ds] dr.
#[test]
fn mean_capture_time_from_reflecting_sphere() {
    const STEPS: u32 = 4096;
    let dr = (ABSORBER - OUTER) / f64::from(STEPS);
    for (g, expected) in [(-4.0, 2.0919036176827013), (4.0, 6.040891644512483)] {
        let rhs = |r: f64, v: f64| (v, (g * Dim3.dw_dr(r, 1.0) - 2.0 / r) * v - 1.0);
        let (mut t, mut v) = (0.0, 0.0);
        for i in 0..STEPS {
            let r = OUTER + f64::from(i) * dr;
            let mid = r + dr / 2.0;
            let (t1, v1) = rhs(r, v);
            let (t2, v2) = rhs(mid, v + dr * v1 / 2.0);
            let (t3, v3) = rhs(mid, v + dr * v2 / 2.0);
            let (t4, v4) = rhs(r + dr, v + dr * v3);
            t += dr * (t1 + 2.0 * t2 + 2.0 * t3 + t4) / 6.0;
            v += dr * (v1 + 2.0 * v2 + 2.0 * v3 + v4) / 6.0;
        }
        // Shift the provisional T(2) = 0 solution to impose T(0.5) = 0.
        check(g, -t, expected);
    }
}
