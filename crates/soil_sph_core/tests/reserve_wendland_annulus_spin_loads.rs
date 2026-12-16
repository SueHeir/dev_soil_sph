//! Kernel diagnostics only. The rational oracles use D(r) = (1-r/2)^4 * (1+2*r).
//! For radial loading, add the homogeneous solutions r and 1/r to the polynomial
//! particular solution to enforce free edges. For shear, integrate term by term.

use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

const BORE: f64 = 0.5;
const RIM: f64 = 2.0;

fn density(r: f64) -> f64 {
    4.0 * PI * Kernel::Dim2.w(r, 1.0) / 7.0
}

fn check(label: &str, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-11,
        "{label}: got {actual}, expected {expected}, absolute error {error:e}"
    );
}

#[test]
fn unit_speed_plane_stress_free_edges() {
    const NU: f64 = 0.25;
    const C: f64 = 1.0 - NU * NU;
    const STEPS: usize = 3072;
    const DR: f64 = (RIM - BORE) / STEPS as f64;

    fn rhs(r: f64, u: f64, v: f64) -> (f64, f64) {
        (v, -v / r + u / (r * r) - C * r * density(r))
    }

    fn shoot(mut u: f64) -> [(f64, f64); 2] {
        let mut v = -NU * u / BORE;
        let mut at_one = (f64::NAN, f64::NAN);
        for i in 0..STEPS {
            let r = BORE + i as f64 * DR;
            if i == STEPS / 3 {
                at_one = (u, v);
            }
            let half = DR / 2.0;
            let (k1, l1) = rhs(r, u, v);
            let (k2, l2) = rhs(r + half, u + half * k1, v + half * l1);
            let (k3, l3) = rhs(r + half, u + half * k2, v + half * l2);
            let (k4, l4) = rhs(r + DR, u + DR * k3, v + DR * l3);
            u += DR * (k1 + 2.0 * (k2 + k3) + k4) / 6.0;
            v += DR * (l1 + 2.0 * (l2 + l3) + l4) / 6.0;
        }
        [at_one, (u, v)]
    }

    let radial = |r: f64, (u, v): (f64, f64)| (v + NU * u / r) / C;
    let hoop = |r: f64, (u, v): (f64, f64)| (u / r + NU * v) / C;
    let f0 = radial(RIM, shoot(0.0)[1]);
    let f1 = radial(RIM, shoot(1.0)[1]);
    let ua = -f0 / (f1 - f0);
    let [one, rim] = shoot(ua);

    check("R(2)", radial(RIM, rim), 0.0);
    check(
        "H(a)",
        hoop(BORE, (ua, -NU * ua / BORE)),
        318897.0 / 1146880.0,
    );
    check("R(1)", radial(1.0, one), -68533.0 / 6881280.0);
    check("H(1)", hoop(1.0, one), 160103.0 / 1376256.0);
    check("u(2)", rim.0, 7371.0 / 81920.0);
}

fn gauss8(lo: f64, hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    const PAIRS: [(f64, f64); 4] = [
        (0.1834346424956498, 0.362683783378362),
        (0.525532409916329, 0.3137066458778873),
        (0.7966664774136267, 0.2223810344533745),
        (0.9602898564975363, 0.1012285362903763),
    ];
    let width = (hi - lo) / 32.0;
    let half = width / 2.0;
    let mut sum = 0.0;
    for i in 0..32 {
        let mid = lo + (f64::from(i) + 0.5) * width;
        for (x, w) in PAIRS {
            sum += w * (f(mid - half * x) + f(mid + half * x));
        }
    }
    half * sum
}

#[test]
fn bore_driven_unit_angular_acceleration_free_rim() {
    let tau = |r: f64| -gauss8(r, RIM, |s| s.powi(3) * density(s)) / (r * r);
    let phi = |r| gauss8(BORE, r, |t| tau(t) / t);

    check("tau(a)", tau(BORE), -33777.0 / 57344.0);
    check("tau(1)", tau(1.0), -577.0 / 8064.0);
    check("phi(1)", phi(1.0), -196181.0 / 1032192.0);
    check("phi(2)", phi(RIM), -23085.0 / 114688.0);
}
