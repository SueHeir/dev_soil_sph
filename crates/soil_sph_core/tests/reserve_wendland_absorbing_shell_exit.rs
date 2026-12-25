use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

const SHELL_MASS: f64 = 79.0 / 256.0;

fn shell_integral(f: impl Fn(f64) -> f64) -> f64 {
    const PANELS: usize = 4096;
    let step = 1.0 / PANELS as f64;
    let mut sum = 0.0;
    for i in 0..=PANELS {
        let r = 1.0 + i as f64 * step;
        let coefficient = match i {
            0 | PANELS => 1.0,
            _ if i % 2 == 0 => 2.0,
            _ => 4.0,
        };
        let density = 4.0 * PI * r * r * Kernel::Dim3.w(r, 1.0);
        sum += coefficient * density * f(r);
    }
    sum * step / 3.0
}

fn assert_close(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-10,
        "expected {expected}, got {actual}, absolute error {error}"
    );
}

#[test]
fn absorbing_shell_mass_inner_probability_and_mean_exit_time() {
    let mass = shell_integral(|_| 1.0);
    assert_close(mass, SHELL_MASS);

    let inner = shell_integral(|r| (2.0 - r) / r);
    let time = shell_integral(|r| (7.0 - r * r - 6.0 / r) / 6.0);
    assert_close(inner / mass, 53.0 / 79.0);
    assert_close(time / mass, 63.0 / 790.0);
}

#[test]
fn discounted_outer_exit_probability() {
    for (k, expected) in [(1.0_f64, 0.286_229_422_110_167_5), (3.0, 0.12023000564387166)] {
        let outer = |r: f64| 2.0 * (k * (r - 1.0)).sinh() / (r * k.sinh());
        assert_close(outer(1.0), 0.0);
        assert_close(outer(2.0), 1.0);
        assert_close(shell_integral(outer) / SHELL_MASS, expected);
    }
}
