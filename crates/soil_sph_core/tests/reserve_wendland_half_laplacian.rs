//! π²h⁴ times the 3D half-Laplacian: h⁴ PV ∫ (W(x) - W(y)) / |x-y|⁴ dy.

use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

#[test]
fn scaled_half_laplacian_at_center() {
    // Integrating (W(0) - W(r))/r² by parts gives a boundary term
    // -W(0)/(2h) that cancels the exterior tail. W'(r)/r is cubic.
    let gauss_legendre = [
        (-0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
        (-0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
        (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
        (0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
    ];
    for h in [0.5_f64, 1.0, 2.0] {
        let mut integral = 0.0;
        for (node, weight) in gauss_legendre {
            let r = h * (1.0 + node);
            integral += h * weight * Kernel::Dim3.dw_dr(r, h) / r;
        }
        let actual = -4.0 * PI * h.powi(4) * integral;
        let error = (actual - 105.0 / 8.0).abs();
        assert!(
            error.is_finite() && error <= 1e-12,
            "h={h}, actual={actual}, error={error:e}"
        );
    }
}

#[test]
fn scaled_half_laplacian_outside_support() {
    // Expanding the angular integral for d > 2 gives the independent series
    // -sum_{k>=0} (k+1) * M_2k / d^(4+2k), with radial beta moments
    // M_2k = 42 * 4^k * [B(2k+3,5) + 4 * B(2k+4,5)] from t = r/(2h).
    let references = [
        (3.0, -0.015_119_716_590_492_254),
        (4.0, -0.004_347_899_432_998_116),
    ];
    const PANELS: u32 = 4096;
    for h in [0.5_f64, 1.0, 2.0] {
        let dr = 2.0 * h / f64::from(PANELS);
        for (d, expected) in references {
            let distance_sq = (d * h).powi(2);
            let mut sum = 0.0;
            for i in 0..=PANELS {
                let r = f64::from(i) * dr;
                let weight = match i {
                    0 | PANELS => 1.0,
                    _ if i % 2 == 0 => 2.0,
                    _ => 4.0,
                };
                sum += weight * r * r * Kernel::Dim3.w(r, h) / (distance_sq - r * r).powi(2);
            }
            let actual = -4.0 * PI * h.powi(4) * dr * sum / 3.0;
            let error = (actual - expected).abs();
            assert!(
                error.is_finite() && error <= 1e-12,
                "h={h}, d={d}, actual={actual}, expected={expected}, error={error:e}"
            );
        }
    }
}
