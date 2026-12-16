//! Independent oracle: density 20r(1-r)^3 gives moments
//! m_j = 120/((j+2)(j+3)(j+4)(j+5)). Expanding the exponential yields
//! F(z) = sum_j m_j [4(z-1)]^j / j!. Its coefficients give the Dwass
//! probabilities by convolution; its smaller fixed point and slope give q and F'(q).

use soil_sph_core::soil_sph_kernel::Kernel::Dim2;
use std::f64::consts::PI;

fn simpson(f: impl Fn(f64) -> f64) -> f64 {
    const PANELS: usize = 4096;
    let h = 1.0 / PANELS as f64;
    let mut sum = f(0.0) + f(1.0);
    for i in 1..PANELS {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * f(i as f64 * h);
    }
    sum * h / 3.0
}

fn check(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 2e-12,
        "got {actual}, expected {expected}, absolute error {error}"
    );
}

#[test]
fn survival_gives_dwass_customer_counts() {
    let mut a = [0.0; 16];
    let mut factorial = 1.0;
    for (k, coefficient) in a.iter_mut().enumerate() {
        let k = k as i32;
        if k > 0 {
            factorial *= f64::from(k);
        }
        let boundary = if k == 0 { 1.0 } else { 0.0 };
        *coefficient = boundary
            + simpson(|r| {
                let x = 4.0 * r;
                let polynomial = if k == 0 {
                    -1.0
                } else {
                    x.powi(k - 1) * (f64::from(k) - x)
                };
                let derivative = 4.0 * (-x).exp() * polynomial / factorial;
                PI * Dim2.w(r, 0.5) / 7.0 * derivative
            });
    }

    let mut power = a;
    for n in 2..=16 {
        power = std::array::from_fn(|degree| (0..=degree).map(|i| power[i] * a[degree - i]).sum());
        let expected = match n {
            2 => 0.099_627_455_178_746_58,
            5 => 0.021_763_376_709_961_395,
            10 => 0.006_426_196_084_999_200,
            16 => 0.002_584_097_950_673_107,
            _ => continue,
        };
        check(power[n - 1] / n as f64, expected);
    }
}

#[test]
fn density_gives_finite_busy_period_probability_and_slope() {
    let integrand = |r: f64, z: f64| {
        let density = -PI * Dim2.dw_dr(r, 0.5) / 7.0;
        density * (-4.0 * r * (1.0 - z)).exp()
    };
    let residual = |z| simpson(|r| integrand(r, z)) - z;
    let (mut lo, mut hi) = (0.0, 0.9);
    assert!(residual(lo) > 0.0 && residual(hi) < 0.0);
    for _ in 0..55 {
        let mid = (lo + hi) / 2.0;
        let value = residual(mid);
        assert!(value.is_finite());
        if value > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let q = (lo + hi) / 2.0;
    check(q, 0.634_683_266_712_015_0);
    check(
        simpson(|r| 4.0 * r * integrand(r, q)),
        0.736_025_407_047_638_4,
    );
}
