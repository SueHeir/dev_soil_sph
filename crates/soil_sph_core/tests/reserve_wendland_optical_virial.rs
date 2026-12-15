//! Expanding P = (1-r/2)^4 (1+2r), D = P' and integrating each r^n as
//! 2^(n+1)/(n+1) on [0,2] gives I = 380/9009, ∫ D² r dr = 10/21,
//! Q = 5018/74613 and ∫ 4 P⁴ D² r dr = 111640/546273.
//! For phase 4P², integration by parts gives J = 2∫ r² (P⁴)' dr = -4Q.

use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

// Positive nodes and weights, reflected about r = 1. The largest integrand
// degree is 29 (r P⁴ D²), within the 16-point Gauss-Legendre limit of 31.
const GL16: [(f64, f64); 8] = [
    (0.09501250983763744, 0.1894506104550685),
    (0.2816035507792589, 0.1826034150449236),
    (0.45801677765722737, 0.16915651939500254),
    (0.6178762444026438, 0.14959598881657674),
    (0.755404408355003, 0.12462897125553387),
    (0.8656312023878318, 0.09515851168249278),
    (0.9445750230732326, 0.06225352393864789),
    (0.9894009349916499, 0.027152459411754096),
];

fn moments(phase_derivative: impl Fn(f64, f64, f64) -> f64) -> [f64; 4] {
    let kernel = Kernel::Dim2;
    let a = 7.0 / (4.0 * PI);
    let [mut i, mut j, mut t, mut q] = [0.0; 4];
    for (x, weight) in GL16 {
        for r in [1.0 - x, 1.0 + x] {
            let p = kernel.w(r, 1.0) / a;
            let d = kernel.dw_dr(r, 1.0) / a;
            let b = phase_derivative(r, p, d);
            let measure = weight * r;
            let p2 = p * p;
            i += measure * r * r * p2;
            j += measure * r * p2 * b;
            t += measure * (d * d + p2 * b * b);
            q += measure * p2 * p2;
        }
    }
    [i, j, t, q]
}

#[track_caller]
fn check(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 2e-12,
        "got {actual}, expected {expected}, absolute error {error:e}"
    );
}

#[test]
fn free_paraxial_waist_after_kerr_screen() {
    let [i, j, t, q] = moments(|_, p, d| 8.0 * p * d);
    check(i, 380.0 / 9009.0);
    check(q, 5018.0 / 74613.0);
    check(j, -4.0 * q);
    check(t, 10.0 / 21.0 + 16.0 * 111640.0 / 546273.0);
    check(-j / t, 0.07181277702694384);
    check(i - j * j / t, 0.02286134355534117);
}

#[test]
fn quadratic_phase_focusing_cubic_virial_bound() {
    // Phase -r², i u_z = -Δu/2 - g |u|² u in two dimensions.
    let [i, j, t, q] = moments(|r, _, _| -2.0 * r);
    check(t - 8.0 * q, 28274.0 / 264537.0);
    let c = t - 10.0 * q;
    check(c, -80390.0 / 2909907.0);

    // For c < 0 and I > 0, I + 2Jz + cz² has one positive zero.
    // Its rationalized form gives a virial bound, not an actual collapse time.
    let bound = i / ((j * j - c * i).sqrt() - j);
    check(bound, 0.240527079864832);
}
