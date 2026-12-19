//! Kernel diagnostics on a unit cantilever clamped at 0 and pinned at 1.
//! The reference values follow from integrating the polynomial
//! p(s) = (1-s)^4 (1+4s) = 1-10s^2+20s^3-15s^4+4s^5 on [0,1].

use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

fn load(s: f64) -> f64 {
    PI * Kernel::Dim2.w(s, 0.5) / 7.0
}

fn gauss8(lo: f64, hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    let mid = (lo + hi) / 2.0;
    let half = (hi - lo) / 2.0;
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

fn check(label: &str, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 2e-11,
        "{label}: got {actual}, expected {expected}, absolute error {error}"
    );
}

#[test]
fn unit_rigidity_prop_reaction_and_midspan_deflection() {
    fn green(x: f64, s: f64) -> f64 {
        let r = x.min(s);
        r * r * (3.0 * x.max(s) - r) / 6.0
    }

    let free = |x| {
        let integrand = |s| green(x, s) * load(s);
        gauss8(0.0, x, integrand) + gauss8(x, 1.0, integrand)
    };
    let reaction = free(1.0) / green(1.0, 1.0);
    check("prop reaction", reaction, 31.0 / 1008.0);
    check(
        "midspan deflection",
        free(0.5) - reaction * green(0.5, 1.0),
        95.0 / 86016.0,
    );
}

#[test]
fn unit_plastic_moment_hinge_and_virtual_work() {
    fn moments(a: f64) -> (f64, f64) {
        // The stationary hinge condition M'(a) = 0 fixes the prop force B.
        let b = gauss8(a, 1.0, load);
        let moment = |x| b * (1.0 - x) - gauss8(x, 1.0, |s| (s - x) * load(s));
        (moment(0.0), moment(a))
    }

    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..55 {
        let a = (lo + hi) / 2.0;
        let (clamp, hinge) = moments(a);
        if clamp + hinge > 0.0 {
            lo = a;
        } else {
            hi = a;
        }
    }

    let a = (lo + hi) / 2.0;
    let (clamp, hinge) = moments(a);
    let multiplier = 1.0 / hinge;
    check("moment balance", clamp + hinge, 0.0);
    check("hinge location", a, 0.396_531_152_379_413);
    check("collapse multiplier", multiplier, 42.384_946_446_458_2);

    let work = |s: f64| load(s) * (s / a).min((1.0 - s) / (1.0 - a));
    let external = multiplier * (gauss8(0.0, a, work) + gauss8(a, 1.0, work));
    check("virtual work", external, 2.0 / a + 1.0 / (1.0 - a));
}
