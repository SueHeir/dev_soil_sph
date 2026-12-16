//! Unregularized continuum bond transfer across x = 0, not discrete solver flux.

use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

fn gauss8(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let mid = (a + b) / 2.0;
    let half = (b - a) / 2.0;
    let mut sum = 0.0;
    for (node, weight) in [
        (0.183_434_642_495_649_8, 0.362_683_783_378_362),
        (0.525_532_409_916_329, 0.313_706_645_877_887_3),
        (0.796_666_477_413_626_7, 0.222_381_034_453_374_5),
        (0.960_289_856_497_536_3, 0.101_228_536_290_376_3),
    ] {
        sum += weight * (f(mid - half * node) + f(mid + half * node));
    }
    half * sum
}

#[test]
fn offset_jump_transfer_from_radial_derivative() {
    // Integrating over mu gives (r-d)^2/(2r), so integration by parts gives
    // T = -2π ∫_d^{2h} (r-d)^2 W' dr = 4π ∫_d^{2h} (r-d) W dr.
    // For Wendland C2, hT = t^6 (7/2 - 2t), t = 1 - d/(2h).
    for h in [0.5, 2.0] {
        for (ratio, expected) in [(0.5, 729.0 / 2048.0), (1.0, 5.0 / 128.0)] {
            let d = ratio * h;
            let transfer = gauss8(d, 2.0 * h, |r| {
                let bond = -2.0 * Kernel::Dim3.dw_dr(r, h) / r;
                let crossing = gauss8(d / r, 1.0, |mu| r * mu - d);
                2.0 * PI * r * r * bond * crossing
            });
            let error = (h * transfer - expected).abs();
            assert!(
                error.is_finite() && error <= 1e-12,
                "h={h}, d={d}, hT={}, error={error:e}",
                h * transfer
            );
        }
    }
}

#[test]
fn cubic_transfer_from_gradient_despite_zero_plane_slope() {
    // The x integral is z^4/2. Integrating over mu and then by parts gives
    // T = -(2π/5) ∫ r^5 W' dr = 2π ∫ r^4 W dr, half the radial
    // second moment of Wendland C2 (4h^2/5).
    for h in [0.5, 2.0] {
        let transfer = gauss8(0.0, 2.0 * h, |r| {
            gauss8(0.0, 1.0, |mu| {
                let z = r * mu;
                let dx = [z, r * (1.0 - mu * mu).sqrt(), 0.0];
                let grad = Kernel::Dim3.grad_w(dx, h);
                let dot = dx[0] * grad[0] + dx[1] * grad[1] + dx[2] * grad[2];
                let bond = -2.0 * dot / (r * r);
                let crossing = gauss8(-z, 0.0, |x| (x + z).powi(3) - x.powi(3));
                2.0 * PI * r * r * bond * crossing
            })
        });
        let scaled = transfer / (h * h);
        let error = (scaled - 2.0 / 5.0).abs();
        assert!(
            error.is_finite() && error <= 1e-12,
            "h={h}, T/h^2={scaled}, error={error:e}"
        );
    }
}
