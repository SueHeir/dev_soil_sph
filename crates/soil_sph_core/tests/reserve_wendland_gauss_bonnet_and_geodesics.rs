//! On the unit disk z = π w(r, 1/2)/7 = (1-r)^4 (1+4r).
//! The independent polynomial slope S = -20r(1-r)^3 gives the reference values.

use soil_sph_core::soil_sph_kernel::Kernel::Dim2;
use std::f64::consts::PI;

fn simpson(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    const N: u32 = 8192;
    let h = (b - a) / f64::from(N);
    let mut sum = f(a) + f(b);
    for i in 1..N {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * f(a + f64::from(i) * h);
    }
    sum * h / 3.0
}

fn check(label: &str, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-11,
        "{label}: got {actual}, expected {expected}, absolute error {error:e}"
    );
}

#[test]
fn gaussian_curvature_matches_boundary_normals() {
    let slope = |r| PI * Dim2.dw_dr(r, 0.5) / 7.0;
    let density = |r: f64| {
        // Stay inside the disk; this stencil differentiates the quartic slope exactly.
        let d = if r < 0.5 { 1.0 / 64.0 } else { -1.0 / 64.0 };
        let s = slope(r);
        let ds = (-25.0 * s + 48.0 * slope(r + d) - 36.0 * slope(r + 2.0 * d)
            + 16.0 * slope(r + 3.0 * d)
            - 3.0 * slope(r + 4.0 * d))
            / (12.0 * d);
        s * ds / (1.0 + s * s).powf(1.5)
    };

    // ∫ K dA = 2π(n_z(a) - n_z(b)), n_z = 1/sqrt(1+S²).
    // S(0) = S(1) = 0 and S(1/4) = -135/64.
    let cap = 3.5916317954002714;
    check("inner disk", 2.0 * PI * simpson(0.0, 0.25, density), cap);
    check(
        "outer annulus",
        2.0 * PI * simpson(0.25, 1.0, density),
        -cap,
    );
}

#[test]
fn clairaut_geodesics_match_polynomial_excesses() {
    // ds² = (1+S²)dr² + r²dφ². Clairaut's b = r² dφ/ds gives
    // (1+S²)(dr/ds)² = 1-b²/r². On the outgoing leg r = b/cos(t),
    // dφ/dt = sqrt(1+S²) and ds/dt = b sqrt(1+S²)/cos²(t).
    // Subtract the flat leg (S=0) and double by symmetry about r=b.
    for (b, azimuth, length) in [
        (0.25_f64, 2.6374600787295543, 1.1099307007672277),
        (0.5, 0.6393515980246572, 0.3736155202483442),
    ] {
        let excess = |t: f64| {
            let r = b / t.cos();
            let [gx, gy, _] = Dim2.grad_w([0.6 * r, 0.8 * r, 0.0], 0.5);
            let s = PI / 7.0 * (0.6 * gx + 0.8 * gy);
            (1.0 + s * s).sqrt() - 1.0
        };
        let end = b.acos();
        check("excess azimuth", 2.0 * simpson(0.0, end, excess), azimuth);
        check(
            "excess length",
            2.0 * b * simpson(0.0, end, |t| excess(t) / t.cos().powi(2)),
            length,
        );
    }
}
