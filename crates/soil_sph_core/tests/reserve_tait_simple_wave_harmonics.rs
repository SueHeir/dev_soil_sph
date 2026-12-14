use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_density_from_pressure, tait_dp_drho, NewtonianFluidParams,
};
use std::f64::consts::TAU;

const N: usize = 4096;
const DQ: f64 = TAU / N as f64;
const TOL: f64 = 1e-10;

fn fluid(gamma: f64) -> NewtonianFluidParams {
    NewtonianFluidParams {
        rho_0: 1.0,
        gamma,
        p_background: 1.0 / gamma,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(1.0)
    }
}

fn bessel_j(n: i32, x: f64) -> f64 {
    let half = x / 2.0;
    let mut term = (1..=n).fold(1.0, |a, k| a * half / f64::from(k));
    let mut sum = term;
    for k in 1..32 {
        term *= -half * half / f64::from(k * (n + k));
        sum += term;
    }
    sum
}

#[test]
fn gamma_three_velocity_harmonics_match_bessel_series() {
    let params = fluid(3.0);
    let a = 0.2;
    let t = 1.5;
    let z = 2.0 * a * t;
    for n in 1..=5 {
        let sum: f64 = (0..N)
            .map(|i| {
                let q = i as f64 * DQ;
                let rho = 1.0 + a * q.sin();
                let c = tait_dp_drho(rho, &params).sqrt();
                let u = c - 1.0;
                let y = q + t * (u + c - 1.0);
                u * (f64::from(n) * y).sin() * (1.0 + z * q.cos())
            })
            .sum();
        let amplitude = 2.0 * sum / N as f64;
        let x = f64::from(n) * z;
        let expected = 2.0 * a * (-1.0_f64).powi(n - 1) * bessel_j(n, x) / x;
        let error = (amplitude - expected).abs();
        assert!(
            error.is_finite() && error <= TOL,
            "n={n}: {amplitude} vs {expected}"
        );
    }
}

#[test]
fn gamma_seven_first_characteristic_crossing_is_at_pi() {
    let params = fluid(7.0);
    let speed: Vec<_> = (0..N)
        .map(|i| {
            let q = i as f64 * DQ;
            let p = (1.0 + 0.3 * q.sin()).powf(7.0 / 3.0) / 7.0;
            let rho = tait_density_from_pressure(p, &params);
            let c = tait_dp_drho(rho, &params).sqrt();
            c + (c - 1.0) / 3.0
        })
        .collect();

    let mut min_slope = f64::INFINITY;
    let mut index = 0;
    for i in 0..N {
        let near = speed[(i + 1) % N] - speed[(i + N - 1) % N];
        let far = speed[(i + 2) % N] - speed[(i + N - 2) % N];
        let slope = (8.0 * near - far) / (12.0 * DQ);
        assert!(slope.is_finite(), "nonfinite slope at sample {i}");
        if slope < min_slope {
            min_slope = slope;
            index = i;
        }
    }

    // Here v(q) = 1 + 0.4 sin(q), so the minimum slope is -0.4 at pi.
    assert_eq!(index, N / 2);
    let crossing = -1.0 / min_slope;
    let error = (crossing - 2.5).abs();
    assert!(
        error.is_finite() && error <= TOL,
        "crossing time: {crossing}"
    );
}
