//! Static tidal response of the spherical density W(r, 1), not an SPH solver test.

use soil_sph_core::soil_sph_kernel::Kernel::Dim3;
use std::f64::consts::PI;

const A: f64 = 21.0 / (16.0 * PI);

// For x = r/2, D = 3/x³ ∫₀ˣ u² (1-u)⁴ (1+4u) du.
// Integrating each power uⁿ of the density multiplies its coefficient by 3/(n+3).
fn mean_density(x: f64) -> f64 {
    let d = 1.0 - 6.0 * x.powi(2) + 10.0 * x.powi(3) - 45.0 * x.powi(4) / 7.0 + 1.5 * x.powi(5);
    A * d
}

fn rk4_to_surface(mut state: f64, rhs: impl Fn(f64, f64) -> f64) -> f64 {
    const STEPS: u32 = 32_768;
    let dt = 20.0 / f64::from(STEPS);
    for i in 0..STEPS {
        let t = -20.0 + f64::from(i) * dt;
        let mid = t + dt / 2.0;
        let k1 = rhs(t, state);
        let k2 = rhs(mid, state + dt * k1 / 2.0);
        let k3 = rhs(mid, state + dt * k2 / 2.0);
        let k4 = rhs(t + dt, state + dt * k3);
        state += dt * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0;
    }
    state
}

fn check(label: &str, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-11,
        "{label}: got {actual}, expected {expected}, absolute error {error:e}"
    );
}

#[test]
fn quadrupole_radau_response() {
    // Density approaches its enclosed mean at the center, giving regular eta = 0.
    let eta = rk4_to_surface(0.0, |t, eta| {
        let x = t.exp();
        let r = 2.0 * x;
        6.0 - eta * (eta - 1.0) - 6.0 * Dim3.w(r, 1.0) * (eta + 1.0) / mean_density(x)
    });
    check("surface eta", eta, 2.5408221771147);

    // At zero surface density the potential slope is eta - 1. Matching r² and
    // r⁻³ gives the induced-to-applied potential ratio at r = 2.
    check("potential k2", (3.0 - eta) / (2.0 + eta), 0.1011221767722);
}

#[test]
fn octupole_potential_response() {
    // The regular central potential scales as r³, so its logarithmic slope is 3.
    let y = rk4_to_surface(3.0, |t, y| {
        let x = t.exp();
        let r = 2.0 * x;
        12.0 - y * (y + 1.0) + 3.0 * r * Dim3.dw_dr(r, 1.0) / mean_density(x)
    });
    check("surface y", y, 2.8092585717655);

    // Matching the exterior r³ and r⁻⁴ terms gives y = (3 - 4 k3)/(1 + k3).
    check("potential k3", (3.0 - y) / (4.0 + y), 0.0280120700696);
}
