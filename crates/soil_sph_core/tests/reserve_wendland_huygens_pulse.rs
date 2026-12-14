//! Kirchhoff averages for the unit-speed 3D wave equation: a kernel crosscheck,
//! not solver validation.
//!
//! Independently, v = r u satisfies the 1D wave equation with odd pulse data
//! g(x) = x (1 - |x|/2)^4 (1 + 2|x|) for |x| < 2 and zero elsewhere.
//! Dividing d'Alembert's solution by r gives [g(r+t) + g(r-t)] / (2r)
//! for initial displacement and the integral of g from r-t to r+t divided
//! by 2r for initial velocity. Evaluating these gives the fractions below.

use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

const A: f64 = 21.0 / (16.0 * PI);
const POINTS: [(f64, f64); 6] = [
    (0.75, 0.5),
    (1.5, 1.0),
    (1.0, 1.0),
    (1.0, 1.5),
    (0.5, 3.0),  // empty wake
    (2.75, 0.5), // ahead of the front
];

fn spherical_average(r: f64, t: f64, f: impl Fn(f64) -> f64) -> f64 {
    // Four-point Gauss-Legendre is exact for each polynomial piece of q f(q).
    let segment = |a: f64, b: f64| {
        let mid = (a + b) / 2.0;
        let half = (b - a) / 2.0;
        let mut sum = 0.0;
        for (node, weight) in [
            (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
            (0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
        ] {
            for q in [mid - half * node, mid + half * node] {
                sum += weight * q * f(q);
            }
        }
        half * sum
    };
    let lo = (r - t).abs();
    let hi = r + t;
    let integral = if lo < 2.0 && 2.0 < hi {
        segment(lo, 2.0) + segment(2.0, hi)
    } else {
        segment(lo, hi)
    };
    integral / (2.0 * r * t)
}

fn check(r: f64, t: f64, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-12,
        "r={r}, t={t}: got {actual}, expected {expected}, absolute error {error}"
    );
}

#[test]
fn wendland_displacement_zero_velocity() {
    let expected = [1673.0 / 8192.0, 27.0 / 256.0, 0.0, -81.0 / 512.0, 0.0, 0.0];
    for ((r, t), target) in POINTS.into_iter().zip(expected) {
        let response = spherical_average(r, t, |q| {
            let m = (q * q - r * r - t * t) / (2.0 * r * t);
            let n = [(1.0 - m * m).sqrt(), 0.0, m];
            let d = [t * n[0], 0.0, r + t * n[2]];
            let grad = Kernel::Dim3.grad_w(d, 1.0);
            let normal = n[0] * grad[0] + n[1] * grad[1] + n[2] * grad[2];
            (Kernel::Dim3.w(q, 1.0) + t * normal) / A
        });
        check(r, t, response, target);
    }
}

#[test]
fn zero_displacement_wendland_velocity() {
    let expected = [
        55301.0 / 344064.0,
        891.0 / 14336.0,
        1.0 / 7.0,
        2673.0 / 28672.0,
        0.0,
        0.0,
    ];
    for ((r, t), target) in POINTS.into_iter().zip(expected) {
        let response = spherical_average(r, t, |q| t * Kernel::Dim3.w(q, 1.0) / A);
        check(r, t, response, target);
    }
}
