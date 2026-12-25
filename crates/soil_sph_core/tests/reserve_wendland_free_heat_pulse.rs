//! Free-space heat convolution at unit diffusivity. Reference values come
//! from an independent radial moment expansion of the Gaussian convolution.

use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

fn simpson_on_support(f: impl Fn(f64) -> f64) -> f64 {
    const PANELS: u32 = 4096;
    let dr = 2.0 / f64::from(PANELS);
    let mut sum = f(0.0) + f(2.0);
    for i in 1..PANELS {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * f(f64::from(i) * dr);
    }
    sum * dr / 3.0
}

fn check(t: f64, actual: f64, expected: f64) {
    assert!(
        actual.is_finite() && (actual - expected).abs() <= 1e-10,
        "t={t}: expected {expected}, got {actual}"
    );
}

#[test]
fn center_temperature() {
    for (t, expected) in [(0.125, 0.163_104_778_418_849_7), (0.5, 0.04418757622437477)] {
        let g = (4.0 * PI * t).powf(-1.5);
        let integral =
            simpson_on_support(|r| r * r * Kernel::Dim3.w(r, 1.0) * (-r * r / (4.0 * t)).exp());
        check(t, 4.0 * PI * g * integral, expected);
    }
}

#[test]
fn outward_conductive_power() {
    const R: f64 = 1.5;
    for (t, expected) in [(0.125, 1.627_380_161_436_571), (0.5, 0.609_277_792_024_497)] {
        let g = (4.0 * PI * t).powf(-1.5);
        let integral = simpson_on_support(|r| {
            let a = R * r / (2.0 * t);
            let angular = if a == 0.0 {
                0.0
            } else {
                ((a - 1.0) * a.exp() + (a + 1.0) * (-a).exp()) / (a * a)
            };
            r * r * Kernel::Dim3.dw_dr(r, 1.0) * (-(R * R + r * r) / (4.0 * t)).exp() * angular
        });
        check(t, -8.0 * PI * PI * R * R * g * integral, expected);
    }
}
