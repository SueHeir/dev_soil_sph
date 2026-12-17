//! With uniform azimuth the density per solid angle is p(x)/(2π). Integrating
//! over the intermediate direction and the final azimuth leaves the mean over
//! relative azimuth of p(x) p(intermediate · final), integrated in x.
//!
//! Independently, projecting p(x) = 3(1+x)^4(3-2x)/32 onto P_l gives moments
//! [1, 4/7, 1/7, -1/42, -1/42, -1/231], then zeros. The spherical addition
//! theorem gives mean_phi P_l(intermediate · final) = P_l(x) P_l(y), so each
//! collision multiplies mode l by its moment. The two-collision references
//! follow from summing (2l+1) lambda_l^2 P_l(y)/2.

use soil_sph_core::soil_sph_kernel::Kernel::Dim2;
use std::f64::consts::{PI, TAU};

fn simpson(f: impl Fn(f64) -> f64) -> f64 {
    const N: u32 = 4096;
    let h = 2.0 / f64::from(N);
    let mut sum = f(-1.0) + f(1.0);
    for i in 1..N {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * f(-1.0 + h * f64::from(i));
    }
    sum * h / 3.0
}

#[track_caller]
fn check(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 2e-11,
        "got {actual}, expected {expected}, absolute error {error}"
    );
}

#[test]
fn two_collision_cosine_density() {
    let p = |x: f64| 3.0 * PI * Dim2.w((1.0 - x) / 2.0, 0.5) / 14.0;
    let cosines: [f64; 16] = std::array::from_fn(|i| (TAU * i as f64 / 16.0).cos());
    for (y, expected) in [
        (-1.0, 0.061688311688311695),
        (0.0, 0.47544642857142855),
        (0.5, 0.7369242086038961),
    ] {
        let density = simpson(|x| {
            let transverse = ((1.0 - x * x) * (1.0 - y * y)).sqrt();
            let mean = cosines
                .iter()
                .map(|c| p(x * y + transverse * c))
                .sum::<f64>()
                / 16.0;
            p(x) * mean
        });
        check(density, expected);
    }
}

// A_l(x) = integral from -1 to x of P_l; the difference vanishes at -1.
fn primitive(l: usize, x: f64) -> f64 {
    if l == 0 {
        return x + 1.0;
    }
    let (mut prev, mut current) = (1.0, x);
    for n in 1..l {
        let n = n as f64;
        (prev, current) = (
            current,
            ((2.0 * n + 1.0) * x * current - n * prev) / (n + 1.0),
        );
    }
    (x * current - prev) / (l + 1) as f64
}

#[test]
fn poisson_backward_hemisphere_without_forward_atom() {
    let exact = [
        1.0,
        4.0 / 7.0,
        1.0 / 7.0,
        -1.0 / 42.0,
        -1.0 / 42.0,
        -1.0 / 231.0,
    ];
    let mut moments = [0.0; 6];
    for (l, lambda) in moments.iter_mut().enumerate() {
        // Integration by parts leaves only p(1) A_l(1) at the boundary.
        *lambda = 1.5 * primitive(l, 1.0)
            - simpson(|x| {
                let dp = -3.0 * PI * Dim2.dw_dr((1.0 - x) / 2.0, 0.5) / 28.0;
                dp * primitive(l, x)
            });
        check(*lambda, exact[l]);
    }

    for (t, expected) in [(1.0_f64, 0.10015000610272688), (4.0, 0.3688898210034555)] {
        // Poisson averaging lambda^n includes n=0 in every mode. Removing
        // that atom also cancels all modes above degree five.
        let probability = moments
            .iter()
            .enumerate()
            .map(|(l, lambda)| {
                let scattered = (t * (lambda - 1.0)).exp() - (-t).exp();
                (2 * l + 1) as f64 / 2.0 * primitive(l, 0.0) * scattered
            })
            .sum();
        check(probability, expected);
    }
}
