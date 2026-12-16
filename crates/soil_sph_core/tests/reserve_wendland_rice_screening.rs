use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

fn simpson(lo: f64, hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    const PANELS: u32 = 1024;
    let dr = (hi - lo) / f64::from(PANELS);
    let mut sum = f(lo) + f(hi);
    for i in 1..PANELS {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * f(lo + f64::from(i) * dr);
    }
    sum * dr / 3.0
}

fn check_integrals(h: f64, endpoints: [f64; 3], integrand: impl Fn(f64, f64, f64, f64) -> f64) {
    let a = 7.0 / (4.0 * PI * h * h);
    let radii = [0.5 * h, h, 1.5 * h];
    for (bounds, values) in radii.windows(2).zip(endpoints.windows(2)) {
        let actual = simpson(bounds[0], bounds[1], |r| {
            let c = Kernel::Dim2.w(r, h) / a;
            let p = Kernel::Dim2.dw_dr(r, h) / a;
            integrand(r, c, p, 1.0 - c * c)
        });
        let expected = values[1] - values[0];
        let error = (actual - expected).abs();
        assert!(
            actual < 0.0 && error.is_finite() && error <= 2e-12,
            "h={h}, radii={bounds:?}: actual={actual}, expected={expected}, error={error}"
        );
    }
}

#[test]
fn signed_crossings_given_positive_origin_match_gaussian_quadrant_law() {
    let correlations: [f64; 3] = [81.0 / 128.0, 3.0 / 16.0, 1.0 / 64.0];
    let endpoints = correlations.map(|c| c.asin() / PI);
    for h in [0.75, 2.0] {
        check_integrals(h, endpoints, |_, _, p, d| p / (PI * d.sqrt()));
    }
}

#[test]
fn signed_distinct_pair_density_matches_annular_screening() {
    let b = [18225.0 / 9823.0, 100.0 / 247.0, 5.0 / 364.0];
    for h in [0.75, 2.0] {
        let endpoints = b.map(|value| value / (2.0 * PI * h * h));
        check_integrals(h, endpoints, |r, c, p, d| {
            let q = -5.0 * (1.0 - r / (2.0 * h)).powi(2) * (1.0 - 2.0 * r / h) / (h * h);
            let g = (-q - c * p * p / d) * (-p / r) / (2.0 * PI * PI * d);
            2.0 * PI * r * g
        });
    }
}
