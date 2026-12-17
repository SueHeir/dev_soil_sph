use soil_sph_core::prelude::Kernel;
use std::f64::consts::PI;

fn gauss12(cuts: &[f64], f: impl Fn(f64) -> f64) -> f64 {
    const PAIRS: [(f64, f64); 6] = [
        (0.125_233_408_511_468_9, 0.249_147_045_813_402_8),
        (0.367_831_498_998_180_2, 0.233_492_536_538_354_8),
        (0.587_317_954_286_617_5, 0.203_167_426_723_065_9),
        (0.769_902_674_194_304_7, 0.160_078_328_543_346_2),
        (0.904_117_256_370_474_9, 0.106_939_325_995_318_4),
        (0.981_560_634_246_719_2, 0.047_175_336_386_511_83),
    ];
    let mut sum = 0.0;
    for interval in cuts.windows(2) {
        let half = (interval[1] - interval[0]) * 0.5;
        if half == 0.0 {
            continue;
        }
        let mid = interval[0] + half;
        for (x, weight) in PAIRS {
            sum += half * weight * (f(mid - half * x) + f(mid + half * x));
        }
    }
    sum
}

#[test]
fn sphere_variation_matches_shell_average() {
    for radius in [3.0, 5.0] {
        let variation = 4.0
            * PI
            * gauss12(&[radius - 2.0, radius, radius + 2.0], |r| {
                let flux = PI
                    * gauss12(&[(r - radius).abs(), 2.0], |s| {
                        s * (r * r + radius * radius - s * s) * Kernel::Dim3.w(s, 1.0)
                    });
                let derivative = -flux / (r * r);
                assert!(
                    derivative.is_finite() && derivative <= 1e-12,
                    "R={radius}, r={r}, C'={derivative}"
                );
                flux
            });
        // Shell averaging subtracts E[s²]/3 from R², with E[s²] = 4/5.
        let expected = 4.0 * PI * (radius * radius - 4.0 / 15.0);
        let error = (variation - expected).abs();
        assert!(
            error.is_finite() && error <= 2e-10,
            "R={radius}, TV={variation}, expected={expected}, error={error}"
        );
    }
}

#[test]
fn slab_variation_per_area_matches_twice_center_occupancy() {
    // Exact 2C(0) from spherical caps: 8π ∫₀² s² W(s) min(1, a/s) ds.
    for (a, expected) in [
        (0.25, 6_071_157.0 / 8_388_608.0),
        (0.75, 14_230_341.0 / 8_388_608.0),
    ] {
        let variation = gauss12(&[0.0, a, 2.0 - a, 2.0 + a], |z| {
            let cuts = [0.0, (z - a).abs(), (z + a).min(2.0), 2.0];
            let derivative = PI
                * gauss12(&cuts, |s| {
                    let upper = ((z + a) / s).min(1.0);
                    let lower = ((z - a) / s).max(-1.0);
                    if upper <= lower {
                        return 0.0;
                    }
                    s * s * Kernel::Dim3.dw_dr(s, 1.0) * (upper * upper - lower * lower)
                });
            assert!(
                derivative.is_finite() && derivative <= 1e-12,
                "a={a}, z={z}, C'={derivative}"
            );
            -2.0 * derivative
        });
        let error = (variation - expected).abs();
        assert!(
            error.is_finite() && error <= 2e-10,
            "a={a}, TV/area={variation}, expected={expected}, error={error}"
        );
    }
}
