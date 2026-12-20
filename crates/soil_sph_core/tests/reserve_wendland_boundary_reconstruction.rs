//! One-sided Wendland reconstruction diagnostics in index units, not solver validation.

use soil_sph_core::soil_sph_kernel::Kernel;

fn check(h: f64, quantity: &str, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 2e-11,
        "{quantity} at h={h}: got {actual}, expected {expected}, absolute error {error}"
    );
}

fn response(coeff: &[f64; 6], degree: i32) -> f64 {
    coeff
        .iter()
        .enumerate()
        .map(|(i, a)| a * (i as f64).powi(degree))
        .sum()
}

#[test]
fn boundary_intercept_from_linear_fit() {
    // At r/h=i/3, integer weights W=(6-i)^4*(3+2*i) give moments
    // (S0,S1,S2)=(9723,9665,19995). The exact intercept row is
    // W_i*(19995-9665*i)/100999160, negative for i=3,4,5.
    for h in [0.75, 2.0] {
        let coeff = std::array::from_fn(|j| {
            let mut y = [0.0; 6];
            y[j] = 1.0;
            let (mut s0, mut s1, mut s2, mut t0, mut t1) = (0.0, 0.0, 0.0, 0.0, 0.0);
            for (i, &value) in y.iter().enumerate() {
                let x = i as f64;
                let w = Kernel::Dim3.w(x * h / 3.0, h);
                s0 += w;
                s1 += w * x;
                s2 += w * x * x;
                t0 += w * value;
                t1 += w * x * value;
            }
            let det = s0 * s2 - s1 * s1;
            assert!(det.is_finite() && det > 0.0, "h={h}, determinant={det}");
            (s2 * t0 - s1 * t1) / det
        });

        check(h, "constant", response(&coeff, 0), 1.0);
        check(h, "linear", response(&coeff, 1), 0.0);
        check(
            h,
            "quadratic",
            response(&coeff, 2),
            -2_094_223.0 / 2_524_979.0,
        );
        check(
            h,
            "signed negative weight",
            coeff.iter().copied().filter(|&a| a < 0.0).sum(),
            -1_021_433.0 / 10_099_916.0,
        );
    }
}

#[test]
fn boundary_slope_from_anchored_quadratic_fit() {
    // For -dw_dr/r proportional to (6-i)^3, the integer moments
    // (S2,S3,S4)=(777,2003,6009) give determinant 656984.
    // Expanding the differences gives the exact row (-168,125,64,0,-16,-5)/164.
    for h in [0.75, 2.0] {
        let coeff = std::array::from_fn(|j| {
            let mut y = [0.0; 6];
            y[j] = 1.0;
            let (mut s2, mut s3, mut s4, mut t1, mut t2) = (0.0, 0.0, 0.0, 0.0, 0.0);
            for (i, &value) in y.iter().enumerate().skip(1) {
                let x = i as f64;
                let r = x * h / 3.0;
                let w = -Kernel::Dim3.dw_dr(r, h) / r;
                let dy = value - y[0];
                s2 += w * x * x;
                s3 += w * x * x * x;
                s4 += w * x * x * x * x;
                t1 += w * x * dy;
                t2 += w * x * x * dy;
            }
            let det = s2 * s4 - s3 * s3;
            assert!(det.is_finite() && det > 0.0, "h={h}, determinant={det}");
            (s4 * t1 - s3 * t2) / det
        });

        check(h, "constant", response(&coeff, 0), 0.0);
        check(h, "linear", response(&coeff, 1), 1.0);
        check(h, "quadratic", response(&coeff, 2), 0.0);
        check(h, "cubic", response(&coeff, 3), -253.0 / 41.0);
        check(
            h,
            "noise variance gain",
            coeff.iter().map(|a| a * a).sum(),
            24_113.0 / 13_448.0,
        );
    }
}
