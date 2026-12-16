//! Hydrogen in atomic units: W is the trial amplitude factor, not the potential.
//! With q=r/h, set F=q^l (1-q/2)^4 (1+2q); the overall amplitude cancels.
//! Independently expanding and integrating q^k as 2^(k+1)/(k+1) on [0,2]
//! gives the integrals of (q²F², q²F'²+l(l+1)F², qF²) as (D,K,C):
//! s: (8/117, 80/231, 14/99); p: (1376/45045, 800/3003, 380/9009).
//! For A=K/(2D), B=C/D, minimizing A/h²-B/h gives h=2A/B and
//! E=-B²/(4A). These are variational energies, not exact eigenvalues.

use soil_sph_core::soil_sph_kernel::Kernel::Dim3;

fn terms(h: f64, l: f64, radial: impl Fn(f64) -> (f64, f64)) -> (f64, f64) {
    // Mirror the positive Gauss-Legendre nodes and map [-1,1] to [0,2h].
    // Eight points integrate all three polynomials (degree at most 14).
    let mut norm = 0.0;
    let mut kinetic = 0.0;
    let mut coulomb = 0.0;
    for (x, weight) in [
        (0.183_434_642_495_649_8, 0.362_683_783_378_362),
        (0.525_532_409_916_329, 0.313_706_645_877_887_3),
        (0.796_666_477_413_626_7, 0.222_381_034_453_374_5),
        (0.960_289_856_497_536_3, 0.101_228_536_290_376_3),
    ] {
        for q in [1.0 - x, 1.0 + x] {
            let r = h * q;
            let dr = h * weight;
            let (value, slope) = radial(r);
            let density = value * value;
            norm += dr * r * r * density;
            kinetic += dr * (r * r * slope * slope + l * (l + 1.0) * density);
            coulomb += dr * r * density;
        }
    }
    assert!(norm.is_finite() && norm > 0.0);
    (kinetic / (2.0 * norm), coulomb / norm)
}

fn check(h: f64, term: &str, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-12,
        "{term} at h={h}: got {actual}, expected {expected}, absolute error {error}"
    );
}

#[test]
fn s_wave_radial_derivative() {
    let optimum = 120.0 / 49.0;
    for h in [0.75, 2.0, optimum] {
        let (t, v) = terms(h, 0.0, |r| (Dim3.w(r, h), Dim3.dw_dr(r, h)));
        check(h, "h²T", h * h * t, 195.0 / 77.0);
        check(h, "hV", h * v, 91.0 / 44.0);
        if h == optimum {
            check(h, "T-V", t - v, -4459.0 / 10560.0);
        }
    }
}

#[test]
fn p_wave_projected_gradient() {
    let n = [2.0 / 7.0, -3.0 / 7.0, 6.0 / 7.0];
    let optimum = 120.0 / 19.0;
    for h in [0.75, 2.0, optimum] {
        let (t, v) = terms(h, 1.0, |r| {
            let w = Dim3.w(r, h);
            let grad = Dim3.grad_w(n.map(|component| r * component), h);
            let projection = n[0] * grad[0] + n[1] * grad[1] + n[2] * grad[2];
            (r * w, w + r * projection)
        });
        check(h, "h²T", h * h * t, 375.0 / 86.0);
        check(h, "hV", h * v, 475.0 / 344.0);
        if h == optimum {
            check(h, "T-V", t - v, -1805.0 / 16512.0);
        }
    }
}
