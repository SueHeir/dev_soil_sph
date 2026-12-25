use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

const TOL: f64 = 1e-11;

// Positive nodes and weights; the other half follows by reflection.
const GL8: [(f64, f64); 4] = [
    (0.1834346424956498, 0.362_683_783_378_362),
    (0.525_532_409_916_329, 0.3137066458778873),
    (0.7966664774136267, 0.2223810344533745),
    (0.9602898564975363, 0.1012285362903763),
];
const GL16: [(f64, f64); 8] = [
    (0.09501250983763744, 0.1894506104550685),
    (0.2816035507792589, 0.1826034150449236),
    (0.4580167776572274, 0.1691565193950025),
    (0.6178762444026438, 0.1495959888165767),
    (0.755_404_408_355_003, 0.1246289712555339),
    (0.8656312023878318, 0.09515851168249278),
    (0.9445750230732326, 0.06225352393864789),
    (0.9894009349916499, 0.02715245941175409),
];

fn integrate(rule: &[(f64, f64)], a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let mid = (a + b) / 2.0;
    let half = (b - a) / 2.0;
    half * rule
        .iter()
        .map(|&(u, w)| w * (f(mid - half * u) + f(mid + half * u)))
        .sum::<f64>()
}

#[test]
fn ball_coverage_covariance_at_unit_mean_count() {
    for h in [0.5_f64, 2.0] {
        let r = 2.0 * h;
        let a = 21.0 / (16.0 * PI * h.powi(3));
        let survival = |x| Kernel::Dim3.w(r * x, h) / a;
        let density = |x| -r * Kernel::Dim3.dw_dr(r * x, h) / a;
        // Intensity times unit-ball volume is 14, the reciprocal third moment.
        let mean = 14.0 * integrate(&GL8, 0.0, 1.0, |x| 3.0 * x * x * survival(x));
        assert!((mean - 1.0).abs() <= TOL, "h={h}, mean={mean}");

        for (t, exact) in [
            (0.25_f64, 22599.0_f64 / 65536.0),
            (0.5, 13.0 / 256.0),
            (0.75, 79.0 / 65536.0),
        ] {
            let overlap = integrate(&GL8, t, 1.0, |x| {
                density(x) * (x.powi(3) - 1.5 * t * x * x + 0.5 * t.powi(3))
            });
            let covariance = (-2.0_f64).exp() * (14.0 * overlap).exp_m1();
            let expected = (-2.0_f64).exp() * exact.exp_m1();
            assert!(
                (covariance - expected).abs() <= TOL,
                "h={h}, t={t}, covariance={covariance}, expected={expected}"
            );
        }
    }
}

#[test]
fn disk_union_euler_density_from_arcs_and_turns() {
    for h in [0.5_f64, 2.0] {
        let r = 2.0 * h;
        let a = 7.0 / (4.0 * PI * h.powi(2));
        let survival = |x| Kernel::Dim2.w(r * x, h) / a;
        let density = |x| -r * Kernel::Dim2.dw_dr(r * x, h) / a;
        let second_moment = 2.0 * integrate(&GL8, 0.0, 1.0, |x| x * survival(x));
        let turns = integrate(&GL8, 0.0, 1.0, |x| {
            integrate(&GL8, 0.0, 1.0, |y| {
                integrate(&GL16, 0.0, PI, |theta| {
                    x * y * density(x) * density(y) * theta * theta.sin()
                })
            })
        });

        for z in [6.0_f64, 9.0, 12.0] {
            let lambda = z / PI;
            let p = (-z * second_moment).exp();
            let arcs = lambda * p;
            let corners = lambda.powi(2) * p * turns;
            let scaled = PI * (arcs - corners);
            let expected = z * (-z / 7.0).exp() * (1.0 - z / 9.0);
            assert!(
                (scaled - expected).abs() <= TOL,
                "h={h}, z={z}, scaled Euler density={scaled}, expected={expected}"
            );
        }
    }
}
