//! Tracer admissibility in the imposed potential Psi = 2 - r, not self-gravity.
//! Failure of isotropy with f >= 0 here is not a kernel defect.

use soil_sph_core::soil_sph_kernel::Kernel::Dim3;
use std::f64::consts::PI;

#[test]
fn eddington_inversion_matches_beta_integrals_and_changes_sign() {
    fn integral(e: f64) -> f64 {
        // Positive nodes on [-1, 1]; pairing and mapping to [0, 1] cancels the factor 2.
        let pairs = [
            (0.183_434_642_495_649_8, 0.362_683_783_378_362),
            (0.525_532_409_916_329, 0.313_706_645_877_887_3),
            (0.796_666_477_413_626_7, 0.222_381_034_453_374_5),
            (0.960_289_856_497_536_3, 0.101_228_536_290_376_3),
        ];
        let slope = |u: f64| -Dim3.dw_dr(2.0 - e * (1.0 - u * u), 1.0);
        e.sqrt()
            * pairs
                .iter()
                .map(|&(x, weight)| weight * (slope((1.0 - x) / 2.0) + slope((1.0 + x) / 2.0)))
                .sum::<f64>()
    }

    let h = 0.0005;
    let norm = 8.0_f64.sqrt() * PI.powi(2);
    let [_, low, _, high] = [0.5, 1.5, 1.75, 1.9].map(|e| {
        let derivative = (integral(e - 2.0 * h) - 8.0 * integral(e - h) + 8.0 * integral(e + h)
            - integral(e + 2.0 * h))
            / (12.0 * h);
        let f = derivative / norm;
        // rho = A Psi^4 (5 - 2 Psi); integrating each slope term uses
        // integral_0^E Psi^n / sqrt(E-Psi) dPsi = E^(n+1/2) B(n+1, 1/2).
        let a = 21.0 / (256.0 * PI);
        let expected = 64.0 * a * e.powf(2.5) * (1.0 - 4.0 * e / 7.0) / norm;
        assert!(
            (f - expected).abs() < 1e-9,
            "E={e}: f={f}, expected {expected}"
        );
        f
    });
    assert!(low > 0.0 && high < 0.0, "f(1.5)={low}, f(1.9)={high}");
}

#[test]
fn scaled_density_increases_outside_but_decreases_near_the_center() {
    // rho(Psi)/sqrt(Psi) = 4 pi sqrt(2) integral_0^Psi f(E) sqrt(1-E/Psi) dE.
    // Increasing Psi increases the weight at each old E and adds a nonnegative
    // interval contribution if f >= 0. Thus the ratio cannot decrease inward.
    let rho = |r| Dim3.w(r, 1.0);
    let deficit = (rho(0.0) - (2.0_f64 / 1.95).sqrt() * rho(0.05)) / rho(0.0);
    assert!(
        (deficit - (-0.006_720_332_632_009_773)).abs() < 1e-12,
        "deficit={deficit}"
    );
    assert!(rho(1.0) >= (1.0_f64 / 0.5).sqrt() * rho(1.5));
}
