use soil_sph_core::soil_sph_constitutive::MaterialParams;
use soil_sph_core::soil_sph_physics::{granular_knudsen, is_dilute_ballistic, SphDiluteGuard};
use std::f64::consts::SQRT_2;

#[test]
fn stratified_column_collision_depth_matches_primitive() {
    const PANELS: u32 = 4096;
    let mat = MaterialParams::glass_beads_v0();
    let dx = 1.0 / f64::from(PANELS);
    let mut sum = 0.0;
    for i in 0..=PANELS {
        let x = f64::from(i) * dx;
        let phi = 0.5 - 0.25 * x;
        let weight = match i {
            0 | PANELS => 1.0,
            _ if i % 2 == 0 => 2.0,
            _ => 4.0,
        };
        sum += weight / granular_knudsen(mat.rho_s * phi, mat.d, &mat);
    }
    let depth = dx * sum / 3.0;
    // F(1/2) - F(1/4), where F(phi) = 1/[4(1-phi)^2] + ln(1-phi)/2.
    let expected = 24.0 * SQRT_2 * (5.0 / 9.0 + (2.0_f64 / 3.0).ln() / 2.0);
    assert!(
        (depth - expected).abs() <= 1e-11,
        "depth={depth}, expected={expected}"
    );
}

#[test]
fn spherical_cloud_exobase_and_exterior_mass_match_closed_forms() {
    let mat = MaterialParams::glass_beads_v0();
    let guard = SphDiluteGuard {
        rho_min_frac: 1e-6,
        kn_cutoff: 9.0 / (28.0 * SQRT_2),
    };
    let ballistic = |r: f64| {
        let phi = (1.0 - r * r) / 2.0;
        let h = mat.d * (0.25 / phi).cbrt();
        is_dilute_ballistic(mat.rho_s * phi, h, &mat, &guard)
    };

    let (mut lo, mut hi) = (0.0, 0.99);
    assert!(!ballistic(lo));
    assert!(ballistic(hi));
    for _ in 0..55 {
        let mid = (lo + hi) / 2.0;
        if ballistic(mid) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let r = (lo + hi) / 2.0;
    let exterior = 1.0 - (5.0 * r.powi(3) - 3.0 * r.powi(5)) / 2.0;
    let expected_r = 1.0 / SQRT_2;
    let expected_exterior = 1.0 - 7.0 / (8.0 * SQRT_2);
    assert!(
        (r - expected_r).abs() <= 1e-12,
        "r={r}, expected={expected_r}"
    );
    assert!(
        (exterior - expected_exterior).abs() <= 1e-12,
        "exterior={exterior}, expected={expected_exterior}"
    );
}
