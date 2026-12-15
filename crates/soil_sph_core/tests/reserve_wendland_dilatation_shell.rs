//! Manufactured kernel crosschecks for eigenstrain e(r) times the identity, lambda = mu = 1.
//! Independent polynomial oracle on the unit ball:
//! e = (1-r)^4*(1+4*r), I = r^3/3 - 2*r^5 + 10*r^6/3 - 15*r^7/7 + r^8/2.
//! The clamped shell gives div(u) - 5*e/3 = 20*(I(1)-I(a))/(5+4*a^3).

use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

const SCALE: f64 = 2.0 * PI / 21.0;

fn e(r: f64) -> f64 {
    SCALE * Kernel::Dim3.w(r, 0.5)
}

fn check(label: &str, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-11,
        "{label}: got {actual}, expected {expected}, absolute error {error}"
    );
}

#[test]
fn free_ball_hoop_stress_reversal() {
    fn moment(r: f64) -> f64 {
        // Five-point Gauss-Legendre integrates the degree-seven integrand exactly.
        let half = r / 2.0;
        let sample = |x: f64| {
            let s = half * (1.0 + x);
            s * s * e(s)
        };
        let pair = |x: f64| sample(-x) + sample(x);
        half * (128.0 / 225.0 * sample(0.0)
            + 0.478_628_670_499_366_5 * pair(0.538_469_310_105_683_1)
            + 0.236_926_885_056_189_1 * pair(0.906_179_845_938_664))
    }

    let c = 4.0 * moment(1.0);
    let u = |r: f64| (5.0 * moment(r) / (r * r) + c * r) / 3.0;
    let hoop = |r: f64| c + 2.0 * u(r) / r - 10.0 * e(r) / 3.0;
    let (mut lo, mut hi) = (0.1, 0.9);
    let (left, right) = (hoop(lo), hoop(hi));
    assert!(left.is_finite() && right.is_finite() && left < 0.0 && right > 0.0);
    for _ in 0..52 {
        let mid = (lo + hi) / 2.0;
        let stress = hoop(mid);
        assert!(stress.is_finite());
        if stress == 0.0 {
            lo = mid;
            hi = mid;
            break;
        } else if stress < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let r = (lo + hi) / 2.0;
    check("reversal radius", r, 0.510_056_618_434_080_7);
    check("hoop stress", hoop(r), 0.0);
    check(
        "radial stress",
        3.0 * c - 4.0 * u(r) / r,
        -0.691_689_624_893_866_9,
    );
}

#[test]
fn clamped_shell_with_free_outer_surface() {
    const A: f64 = 0.25;
    const STEPS: usize = 2048;
    const H: f64 = (1.0 - A) / STEPS as f64;

    fn rhs(r: f64, u: f64, v: f64) -> (f64, f64) {
        let de = SCALE * Kernel::Dim3.dw_dr(r, 0.5);
        (v, -2.0 * v / r + 2.0 * u / (r * r) + 5.0 / 3.0 * de)
    }

    fn shoot(slope: f64) -> (f64, f64) {
        let (mut u, mut v) = (0.0, slope);
        let half = H / 2.0;
        for i in 0..STEPS {
            let r = A + i as f64 * H;
            let (u1, v1) = rhs(r, u, v);
            let (u2, v2) = rhs(r + half, u + half * u1, v + half * v1);
            let (u3, v3) = rhs(r + half, u + half * u2, v + half * v2);
            let (u4, v4) = rhs(r + H, u + H * u3, v + H * v3);
            u += H / 6.0 * (u1 + 2.0 * u2 + 2.0 * u3 + u4);
            v += H / 6.0 * (v1 + 2.0 * v2 + 2.0 * v3 + v4);
        }
        (u, 3.0 * v + 2.0 * u)
    }

    let (_, f0) = shoot(0.0);
    let (_, f2) = shoot(2.0);
    assert!(f0.is_finite() && f2.is_finite() && f0 < 0.0 && f2 > 0.0);
    let slope = -2.0 * f0 / (f2 - f0);
    let (outer_u, residual) = shoot(slope);
    check("initial slope", slope, 16245.0 / 14336.0);
    check("outer displacement", outer_u, 3375.0 / 57344.0);
    check(
        "inner radial stress",
        3.0 * slope - 5.0 * e(A),
        3375.0 / 14336.0,
    );
    check("outer residual", residual, 0.0);
}
