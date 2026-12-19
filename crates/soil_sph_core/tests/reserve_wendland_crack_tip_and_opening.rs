//! Weight-function diagnostics for a central crack of unit half-length in an
//! infinite elastic plane, not a validation of the solver.
//!
//! Independent references use P(x) = 1 - 10x² + 20x³ - 15x⁴ + 4x⁵ on [0, 1].
//! For M_n = ∫₀^(π/2) cosⁿ(t) dt, M_0 = π/2, M_1 = 1 and M_n = (n-1) M_(n-2)/n.
//! Each monomial contributes M_n ± M_(n+2)/2 for the tips before scaling by 2/π.
//! For opening, integration by parts gives ∫₀¹ xⁿ acosh(1/x) dx = M_n/(n+1).

use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::{FRAC_PI_2, PI};

fn pressure(x: f64) -> f64 {
    PI * Kernel::Dim2.w(x.abs(), 0.5) / 7.0
}

fn normalized_simpson(f: impl Fn(f64) -> f64) -> f64 {
    const PANELS: u32 = 2048;
    let dt = FRAC_PI_2 / f64::from(PANELS);
    let mut sum = f(0.0) + f(FRAC_PI_2);
    for i in 1..PANELS {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * f(f64::from(i) * dt);
    }
    (2.0 / PI) * dt * sum / 3.0
}

fn check(label: &str, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 2e-11,
        "{label}: got {actual}, expected {expected}, absolute error {error:e}"
    );
}

#[test]
fn asymmetric_mode_i_tip_intensities() {
    // Pairing load positions ±x for P(x)(1+x/2) gives 1 ± x²/2.
    let intensity = |sign: f64| {
        normalized_simpson(|t| {
            let x = t.cos();
            pressure(x) * (1.0 + sign * x * x / 2.0)
        })
    };
    check("right K_I/sqrt(pi)", intensity(1.0), 0.2299936285531978);
    check("left K_I/sqrt(pi)", intensity(-1.0), 0.21277799668398673);
}

#[test]
fn symmetric_central_opening() {
    let opening = normalized_simpson(|t| {
        if t == 0.0 {
            return 0.0;
        }
        let (s, c) = t.sin_cos();
        let x = s.powi(6);
        let jacobian = 6.0 * s.powi(5) * c;
        pressure(x) * (1.0 / x).acosh() * jacobian
    });
    check("E' COD(0)/4", opening, 0.556752938067078);
}
