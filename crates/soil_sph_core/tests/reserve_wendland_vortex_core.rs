use soil_sph_core::soil_sph_kernel::Kernel::Dim2;
use std::f64::consts::PI;

fn gauss8_from_zero(end: f64, f: impl Fn(f64) -> f64) -> f64 {
    let half = end * 0.5;
    let mut sum = 0.0;
    for (node, weight) in [
        (0.183_434_642_495_649_8, 0.362_683_783_378_362),
        (0.525_532_409_916_329, 0.313_706_645_877_887_3),
        (0.796_666_477_413_626_7, 0.222_381_034_453_374_48),
        (0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
    ] {
        sum += weight * (f(half * (1.0 - node)) + f(half * (1.0 + node)));
    }
    half * sum
}

#[test]
fn vortex_speed_peaks_at_nonzero_core_radius() {
    let mass = |r| 2.0 * PI * gauss8_from_zero(r, |s| s * Dim2.w(s, 1.0));
    let scaled_slope = |r: f64| 2.0 * PI * r * r * Dim2.w(r, 1.0) - mass(r);
    let (mut lo, mut hi) = (0.1, 1.9);
    assert!(scaled_slope(lo) > 0.0 && scaled_slope(hi) < 0.0);

    for _ in 0..44 {
        let mid = (lo + hi) * 0.5;
        if scaled_slope(mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }

    let radius = (lo + hi) * 0.5;
    let speed = mass(radius) / radius;
    assert!(scaled_slope(radius - 1e-6) > 0.0);
    assert!(scaled_slope(radius + 1e-6) < 0.0);
    assert!(
        (radius - 0.877_785_792_967_767_5).abs() < 1e-11,
        "radius = {radius}"
    );
    assert!(
        (speed - 0.839_172_719_496_641_3).abs() < 1e-11,
        "speed = {speed}"
    );
}

#[test]
fn kernel_gradient_recovers_unit_mass_and_vortex_pressure_deficit() {
    let mass = |r: f64| {
        let moment = gauss8_from_zero(r, |s| s * s * Dim2.dw_dr(s, 1.0));
        PI * (r * r * Dim2.w(r, 1.0) - moment)
    };
    let total = mass(2.0);
    assert!((total - 1.0).abs() < 1e-12, "M(2) = {total}");

    let interior = gauss8_from_zero(2.0, |r| mass(r).powi(2) / r.powi(3));
    let deficit = interior + 1.0 / 8.0;
    assert!(
        (deficit - 9497.0 / 7920.0).abs() < 1e-11,
        "deficit = {deficit}"
    );
}
