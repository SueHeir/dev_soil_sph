//! Reversal drift and apparent yielding under rigid spin are discrete Euler
//! artifacts of the Jaumann update, not evidence of physical yielding.

use soil_sph_core::soil_sph_constitutive::{equiv_shear_stress, update_stress, MaterialParams};

#[track_caller]
fn close(actual: f64, expected: f64) {
    assert!(
        actual.is_finite() && (actual - expected).abs() <= 1e-11,
        "expected {expected}, got {actual}"
    );
}

fn step(stress: &mut [f64; 6], xy: f64, yx: f64) -> (f64, f64) {
    let params = MaterialParams {
        rho_c: 1.0,
        rho_s: 4.0,
        k_bulk: 4.0,
        g_shear: 1.0,
        mu_s: 0.5,
        mu_2: 1.0,
        d: 1.0,
        i0: 0.75,
        ..MaterialParams::glass_beads_v0()
    };
    let gradient = [0.0, xy, 0.0, yx, 0.0, 0.0, 0.0, 0.0, 0.0];
    let out = update_stress(stress, &gradient, 2.0, 1.0, &params);
    assert!(!out.disconnected);
    close(out.pressure, 4.0);
    assert!(out
        .sigma
        .iter()
        .chain(&out.dev_stress)
        .all(|x| x.is_finite()));
    assert!(out.gamma_dot_p.is_finite());
    *stress = out.dev_stress;
    let radius = equiv_shear_stress(stress);
    assert!(radius.is_finite());
    (radius, out.gamma_dot_p)
}

#[test]
fn euler_shear_reversal_residual_decreases_with_refinement() {
    fn reversal(n: i32, h: f64) -> f64 {
        let mut stress = [0.0; 6];
        for xy in [h, -h] {
            for _ in 0..n {
                let (_, rate) = step(&mut stress, xy, 0.0);
                assert_eq!(rate, 0.0);
            }
        }
        // For z = sxx + i*sxy, each step multiplies z+1 by 1+i*Lxy.
        // Opposite steps give conjugate factors with product 1+h².
        let a = (1.0 + h * h).powi(n) - 1.0;
        for (actual, expected) in stress.into_iter().zip([a, -a, 0.0, 0.0, 0.0, 0.0]) {
            close(actual, expected);
        }
        stress[0]
    }

    let coarse = reversal(8, 0.25);
    let fine = reversal(16, 0.125);
    assert!(0.0 < fine && fine < coarse);
}

#[test]
fn euler_spin_triggers_apparent_yield_on_step_four() {
    let mut stress = [1.0, -1.0, 0.0, 0.0, 0.0, 0.0];
    for n in 1..=128 {
        let (radius, rate) = step(&mut stress, 0.375, -0.375);
        // Pure spin multiplies the trial radius by |1 + 3i/4| = 5/4.
        if n <= 3 {
            close(radius, 1.25_f64.powi(n));
            assert_eq!(rate, 0.0);
        } else {
            assert!(rate > 0.0, "step {n}: rate {rate}");
        }
        if n == 128 {
            // At the radial fixed point, (r/4)(4-r) = 0.75(r-2).
            // The positive root is 3 and the rate is 5r/4 - r.
            close(radius, 3.0);
            close(rate, 0.75);
        }
    }
}
