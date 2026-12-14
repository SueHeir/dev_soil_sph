use soil_sph_core::soil_sph_kernel::Kernel::Dim3;
use std::f64::consts::PI;

const Y: [f64; 3] = [1.0, -2.0, 3.0];

fn normalization(h: f64) -> f64 {
    21.0 / (16.0 * PI * h.powi(3))
}

// K has unit diagonal, nearest neighbors b = 3/16 and zero corners.
// Eliminating the endpoints gives (1 - 2b²) z1 = k1 - b(k0 + k2),
// with z0 = k0 - b z1 and z2 = k2 - b z1.
fn solve(h: f64, k: [f64; 3]) -> [f64; 3] {
    let sites = [-h, 0.0, h];
    let a = normalization(h);
    let matrix = sites.map(|x| sites.map(|s| Dim3.w((x - s).abs(), h) / a));
    check(h, matrix[0][2], 0.0);
    check(h, matrix[2][0], 0.0);
    let [[d0, b0, _], [l, d1, r], [_, b2, d2]] = matrix;
    let z1 = (k[1] - l * k[0] / d0 - r * k[2] / d2) / (d1 - l * b0 / d0 - r * b2 / d2);
    [(k[0] - b0 * z1) / d0, z1, (k[2] - b2 * z1) / d2]
}

fn dot(x: [f64; 3], y: [f64; 3]) -> f64 {
    x[0] * y[0] + x[1] * y[1] + x[2] * y[2]
}

fn check(h: f64, actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-11,
        "h={h}: got {actual}, expected {expected}"
    );
}

#[test]
fn conditional_value() {
    // At distances (3/2, 1/2, 1/2), the normalized polynomial gives k = (2,81,81)/128.
    for h in [0.75_f64, 2.0] {
        let k = [-h, 0.0, h].map(|s| Dim3.w((0.5 * h - s).abs(), h) / normalization(h));
        let z = solve(h, k);
        check(h, dot(z, Y), 6121.0 / 15232.0);
        check(h, 1.0 - dot(k, z), 1240713.0 / 3899392.0);
    }
}

#[test]
fn conditional_dimensionless_derivative() {
    // For signed offset t, f'(t) = -5t(1-|t|/2)^3 gives k = (-15,-135,135)/128.
    // The prior derivative variance is the mixed derivative -f''(0) = 5.
    for h in [0.75_f64, 2.0] {
        let k =
            [-h, 0.0, h].map(|s| h * Dim3.grad_w([0.5 * h - s, 0.0, 0.0], h)[0] / normalization(h));
        let z = solve(h, k);
        check(h, dot(z, Y), 7275.0 / 1088.0);
        check(h, 5.0 - dot(k, z), 312695.0 / 139264.0);
    }
}
