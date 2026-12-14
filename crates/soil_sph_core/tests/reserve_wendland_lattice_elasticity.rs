//! Discrete shell shear curvature, not a continuum stability criterion.
//! At |s| <= 2/512 even the closer next shell stays beyond support:
//! (1 - |s|) * 1.5 * sqrt(2) > 2.

use soil_sph_core::soil_sph_kernel::Kernel::Dim2;
use std::f64::consts::{FRAC_PI_4, PI, TAU};

const A: f64 = 7.0 / (4.0 * PI);
const STEP: f64 = 1.0 / 512.0;

fn shell(count: u32, angle: f64, s: f64) -> impl Iterator<Item = [f64; 3]> {
    (0..count).map(move |i| {
        let theta = angle + TAU * f64::from(i) / f64::from(count);
        let (sin, cos) = theta.sin_cos();
        let (x, y) = (1.5 * cos, 1.5 * sin);
        [x + s * y, y, 0.0]
    })
}

// For f = w/A at R = 1.5, f' = -15/128 and f'' = 5/8. Each vector
// contributes R² f'' cos²θ sin²θ + R f' sin⁴θ to the shear curvature.
fn check_curvature(angle: f64, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-9,
        "angle={angle}, curvature={actual}, expected={expected}, error={error:e}"
    );
}

#[test]
fn square_weight_curvature_changes_sign_under_rotation() {
    // Angular sums (Σ cos²θ sin²θ, Σ sin⁴θ) are (0, 2) and (1, 1).
    for (angle, expected) in [(0.0, -45.0 / 128.0), (FRAC_PI_4, 315.0 / 256.0)] {
        let weight = |s| {
            shell(4, angle, s)
                .map(|[x, y, _]| Dim2.w(x.hypot(y), 1.0) / A)
                .sum::<f64>()
        };
        let curvature = (-weight(-2.0 * STEP) + 16.0 * weight(-STEP) - 30.0 * weight(0.0)
            + 16.0 * weight(STEP)
            - weight(2.0 * STEP))
            / (12.0 * STEP * STEP);
        check_curvature(angle, curvature, expected);
    }
}

#[test]
fn triangular_gradient_curvature_matches_at_both_orientations() {
    // Both orientations give angular sums (3/4, 9/4).
    for angle in [0.0, FRAC_PI_4] {
        let slope = |s| {
            shell(6, angle, s)
                .map(|dx| dx[1] * Dim2.grad_w(dx, 1.0)[0] / A)
                .sum::<f64>()
        };
        let curvature = (slope(-2.0 * STEP) - 8.0 * slope(-STEP) + 8.0 * slope(STEP)
            - slope(2.0 * STEP))
            / (12.0 * STEP);
        check_curvature(angle, curvature, 675.0 / 1024.0);
    }
}
