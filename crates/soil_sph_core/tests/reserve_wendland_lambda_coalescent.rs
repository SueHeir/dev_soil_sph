//! Dim2 kernel identities only. The independent rational oracle integrates
//! g(x) * 20x(1-x)^3 to give r_k = C(b,k)*20*(k-1)!*(b-k+3)!/(b+3)!.
//! Both sets of checkpoints use these rates in exact rational recurrences.

use soil_sph_core::soil_sph_kernel::Kernel::Dim2;
use std::f64::consts::PI;

fn gauss_legendre_8(f: impl Fn(f64) -> f64) -> f64 {
    // Pair symmetric nodes of the [-1,1] rule and map to [0,1].
    [
        (0.1834346424956498, 0.362683783378362),
        (0.525532409916329, 0.31370664587788727),
        (0.7966664774136267, 0.22238103445337448),
        (0.9602898564975363, 0.10122853629037626),
    ]
    .into_iter()
    .map(|(x, weight)| 0.5 * weight * (f(0.5 - 0.5 * x) + f(0.5 + 0.5 * x)))
    .sum()
}

fn choose(b: usize, k: usize) -> f64 {
    (1..=k).fold(1, |n, i| n * (b + 1 - i) / i) as f64
}

fn check(b: usize, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 2e-13,
        "b={b}: got {actual}, expected {expected}, absolute error {error}"
    );
}

#[test]
fn mrca_time_laplace_transform_from_radial_derivative() {
    let mut a = [0.0; 13];
    a[1] = 1.0;
    for b in 2..=12 {
        let mut total = 0.0;
        let mut weighted = 0.0;
        for k in 2..=b {
            let rate = choose(b, k)
                * gauss_legendre_8(|x| {
                    let g = x.powi((k - 2) as i32) * (1.0 - x).powi((b - k) as i32);
                    g * (-PI * Dim2.dw_dr(x, 0.5) / 7.0)
                });
            total += rate;
            weighted += rate * a[b - k + 1];
        }
        a[b] = weighted / (total + 0.75);
    }
    check(5, a[5], 0.401641211947841);
    check(8, a[8], 0.35310546450777025);
    check(12, a[12], 0.32156796176437547);
}

#[test]
fn tagged_first_merger_of_at_least_four_from_kernel_values() {
    let mut p = [0.0; 13];
    for b in 2..=12 {
        let mut total = 0.0;
        let mut weighted = 0.0;
        for k in 2..=b {
            let m = (k - 2) as i32;
            let n = (b - k) as i32;
            let g_zero = if m == 0 { 1.0 } else { 0.0 };
            let integral = gauss_legendre_8(|x| {
                let mut derivative = 0.0;
                if m > 0 {
                    derivative += f64::from(m) * x.powi(m - 1) * (1.0 - x).powi(n);
                }
                if n > 0 {
                    derivative -= f64::from(n) * x.powi(m) * (1.0 - x).powi(n - 1);
                }
                derivative * PI * Dim2.w(x, 0.5) / 7.0
            });
            let rate = choose(b, k) * (g_zero + integral);
            let tagged = if k >= 4 { k as f64 } else { 0.0 };
            total += rate;
            weighted += rate * (tagged + (b - k) as f64 * p[b - k + 1]);
        }
        p[b] = weighted / (b as f64 * total);
    }
    check(5, p[5], 0.08448496109627221);
    check(8, p[8], 0.21353237947342427);
    check(12, p[12], 0.33874379789364095);
}
