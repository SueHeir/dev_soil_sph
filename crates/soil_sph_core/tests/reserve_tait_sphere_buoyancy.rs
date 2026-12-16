//! Manufactured hydrostatic EOS traction checks, not dynamic solver validation.

use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_hydrostatic_density, tait_pressure, NewtonianFluidParams,
};

fn fluid(gamma: f64) -> NewtonianFluidParams {
    NewtonianFluidParams {
        rho_0: 1.0,
        gamma,
        p_background: 0.0,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(1.0)
    }
}

fn force_over_pi(depth: f64, params: &NewtonianFluidParams) -> f64 {
    const PANELS: usize = 1024;
    let start = (-depth).max(-1.0);
    let du = (1.0 - start) / PANELS as f64;
    let mut sum = 0.0;
    for i in 0..=PANELS {
        let u = start + i as f64 * du;
        let rho = tait_hydrostatic_density(depth + u, 1.0, params);
        assert!(rho.is_finite());
        let weight = match i {
            0 | PANELS => 1.0,
            _ if i % 2 == 0 => 2.0,
            _ => 4.0,
        };
        sum += weight * 2.0 * u * tait_pressure(rho, params);
    }
    let force = sum * du / 3.0;
    assert!(force.is_finite(), "center depth {depth}");
    force
}

#[track_caller]
fn check(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-10,
        "got {actual}, expected {expected}"
    );
}

fn bisect(mut lo: f64, mut hi: f64, target: f64, force: impl Fn(f64) -> f64) -> f64 {
    assert!(force(lo) < target && target < force(hi));
    for _ in 0..48 {
        let mid = (lo + hi) / 2.0;
        if force(mid) < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let root = (lo + hi) / 2.0;
    check(force(root), target);
    root
}

#[test]
fn submerged_sphere_includes_density_second_moment() {
    let params = fluid(1.5);
    let force = |depth| force_over_pi(depth, &params);
    for depth in [1.25, 2.0, 3.0] {
        let actual = force(depth);
        let center_density = (1.0 + depth / 2.0).powi(2);
        // The unit ball's volume average of u² is 1/5.
        check(actual, (4.0 / 3.0) * (center_density + 1.0 / 20.0));
        check(actual - (4.0 / 3.0) * center_density, 1.0 / 15.0);
    }
    check(bisect(1.25, 3.0, 5.4, force), 2.0);
}

#[test]
fn partially_immersed_sphere_matches_displaced_slices() {
    let params = fluid(2.0);
    let force = |h| force_over_pi(h - 1.0, &params);
    for h in [0.25_f64, 0.5, 1.0, 1.5] {
        // Integrate (1 + h - t)(2t - t²) from the bottom tip to t = h.
        check(force(h), h.powi(2) - h.powi(4) / 12.0);
    }
    check(bisect(0.25, 1.0, 47.0 / 192.0, force), 0.5);
}
