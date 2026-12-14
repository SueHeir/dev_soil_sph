use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, PI};

fn gauss16(lo: f64, hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    // Positive nodes and weights on [-1, 1]; reflect about the interval midpoint.
    const RULE: [(f64, f64); 8] = [
        (0.095_012_509_837_637_44, 0.189_450_610_455_068_5),
        (0.281_603_550_779_258_9, 0.182_603_415_044_923_58),
        (0.458_016_777_657_227_37, 0.169_156_519_395_002_54),
        (0.617_876_244_402_643_8, 0.149_595_988_816_576_74),
        (0.755_404_408_355_003, 0.124_628_971_255_533_88),
        (0.865_631_202_387_831_8, 0.095_158_511_682_492_79),
        (0.944_575_023_073_232_6, 0.062_253_523_938_647_89),
        (0.989_400_934_991_649_9, 0.027_152_459_411_754_096),
    ];
    let mid = (lo + hi) * 0.5;
    let half = (hi - lo) * 0.5;
    half * RULE
        .iter()
        .map(|&(x, w)| w * (f(mid - half * x) + f(mid + half * x)))
        .sum::<f64>()
}

#[test]
fn box_leakage_includes_faces_edges_and_corners() {
    let kernel = Kernel::Dim3;
    for h in [0.5, 1.0] {
        let leakage = 8.0
            * gauss16(0.0, kernel.support_radius(h), |r| {
                let angular = gauss16(0.0, FRAC_PI_2, |theta| {
                    let (s, c) = theta.sin_cos();
                    s * gauss16(0.0, FRAC_PI_2, |phi| {
                        let x = r * s * phi.cos();
                        let y = r * s * phi.sin();
                        let z = r * c;
                        60.0 - (3.0 - x) * (4.0 - y) * (5.0 - z)
                    })
                });
                kernel.w(r, h) * r * r * angular
            });

        // Sphere means of |u1|, |u1 u2|, |u1 u2 u3|: 1/2, 2/(3π), 1/(4π).
        // Under 4πr²W dr, moments of r/h of orders 1..3 are 5/6, 4/5, 28/33.
        let faces = 235.0 * h / 12.0;
        let edges = 32.0 * h.powi(2) / (5.0 * PI);
        let corners = 7.0 * h.powi(3) / (33.0 * PI);
        let expected = faces - edges + corners;
        let error = (leakage - expected).abs();
        assert!(
            error.is_finite() && error <= 1e-11,
            "h={h}: leakage={leakage}, expected={expected}, error={error:e}"
        );
    }
}

#[test]
fn parallelogram_leakage_log_bandwidth_derivative() {
    let kernel = Kernel::Dim2;
    for a in [FRAC_PI_3, FRAC_PI_2] {
        let cuts = [0.0, FRAC_PI_2, FRAC_PI_2 + a, PI];
        for h in [0.5, 1.0] {
            let derivative = 2.0
                * cuts
                    .windows(2)
                    .filter(|pair| pair[0] < pair[1])
                    .map(|pair| {
                        gauss16(pair[0], pair[1], |t| {
                            let u = t.cos().abs();
                            let v = (t - a).cos().abs();
                            gauss16(0.0, kernel.support_radius(h), |r| {
                                let loss = (12.0 - (3.0 - r * u) * (4.0 - r * v)) / a.sin();
                                let log_derivative = -2.0 * kernel.w(r, h) - r * kernel.dw_dr(r, h);
                                log_derivative * loss * r
                            })
                        })
                    })
                    .sum::<f64>();

            // Circle means: E[u] = E[v] = 2/π, E[uv] = angular_factor/π.
            // Under 2πrW dr, E[r] = 2h/3 and E[r²] = 5h²/9; h∂h multiplies each by its degree.
            let angular_factor = a.sin() + (FRAC_PI_2 - a) * a.cos();
            let expected =
                (28.0 * h / (3.0 * PI) - 10.0 * h.powi(2) * angular_factor / (9.0 * PI)) / a.sin();
            let error = (derivative - expected).abs();
            assert!(
                error.is_finite() && error <= 1e-11,
                "h={h}, a={a}: derivative={derivative}, expected={expected}, error={error:e}"
            );
        }
    }
}
