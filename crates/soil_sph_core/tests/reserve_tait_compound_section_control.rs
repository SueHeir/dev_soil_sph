//! Hydrostatic section diagnostics only; these do not exercise the flow solver.

use soil_sph_core::prelude::{
    tait_dp_drho, tait_hydrostatic_density, tait_pressure, NewtonianFluidParams,
};

fn fluid() -> NewtonianFluidParams {
    NewtonianFluidParams {
        rho_0: 1.0,
        gamma: 2.0,
        p_background: 0.0,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(1.0)
    }
}

fn simpson(depth: f64, f: impl Fn(f64) -> f64) -> f64 {
    let step = depth / 32.0;
    let mut sum = f(0.0) + f(depth);
    for i in 1..32 {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * f(f64::from(i) * step);
    }
    sum * step / 3.0
}

#[track_caller]
fn close(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 2e-11,
        "expected {expected}, got {actual}, error {error}"
    );
}

fn bisect(mut lo: f64, mut hi: f64, residual: impl Fn(f64) -> f64) -> f64 {
    let left = residual(lo);
    let right = residual(hi);
    assert!(
        left.is_finite() && left < 0.0 && right.is_finite() && right > 0.0,
        "invalid bracket [{lo}, {hi}]: {left}, {right}"
    );
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        let value = residual(mid);
        assert!(value.is_finite(), "nonfinite residual at {mid}");
        if value < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let root = (lo + hi) / 2.0;
    close(residual(root), 0.0);
    root
}

#[test]
fn triangular_section_has_expected_critical_depths() {
    let params = fluid();
    let section = |h: f64| {
        let density = |z| tait_hydrostatic_density(h - z, 1.0, &params);
        let mass = simpson(h, |z| 2.0 * z * density(z));
        // The moving surface contributes width 2H times unit surface density.
        let slope = 2.0 * h
            + simpson(h, |z| {
                let rho = density(z);
                2.0 * z * rho / tait_dp_drho(rho, &params)
            });
        (mass, slope)
    };

    // With rho = 1 + H - z, M = H² + H³/3 and M' = 2H + H².
    for (q2, expected) in [(64.0 / 81.0, 1.0), (1000.0 / 27.0, 2.0)] {
        let stationary = |h| {
            let (mass, slope) = section(h);
            mass.powi(3) - q2 * slope
        };
        let critical = bisect(0.25, 3.0, stationary);
        close(critical, expected);
        let (mass, slope) = section(critical);
        close(mass, expected.powi(2) + expected.powi(3) / 3.0);
        close(slope, 2.0 * expected + expected.powi(2));

        let energy_derivative = |h| {
            let (mass, slope) = section(h);
            1.0 - q2 * slope / mass.powi(3)
        };
        let below = energy_derivative(critical - 0.05);
        let above = energy_derivative(critical + 0.05);
        assert!(below.is_finite() && below < 0.0);
        assert!(above.is_finite() && above > 0.0);
    }
}

#[test]
fn compound_section_conjugate_depth_and_energy_loss() {
    let params = fluid();
    let q2 = 1425.0 / 992.0;
    let section = |h: f64| {
        let mut mass = 0.0;
        let mut thrust = 0.0;
        for (bed, width) in [(0.0, 1.0), (1.0, 3.0)] {
            if h > bed {
                let density = |d| tait_hydrostatic_density(d, 1.0, &params);
                mass += width * simpson(h - bed, density);
                thrust += width * simpson(h - bed, |d| tait_pressure(density(d), &params));
            }
        }
        (mass, thrust)
    };

    // Unit-width primitives m(d) = d + d²/2 and p(d) = d²/2 + d³/6
    // give the pairs below by adding three extra strips of depth H - 1 when wet.
    let upstream = 0.5;
    let (m1, p1) = section(upstream);
    close(m1, 5.0 / 8.0);
    close(p1, 7.0 / 48.0);
    let flux = p1 + q2 / m1;
    let downstream = bisect(1.25, 2.0, |h| {
        let (mass, thrust) = section(h);
        thrust + q2 / mass - flux
    });
    close(downstream, 1.5);
    let (m2, p2) = section(downstream);
    close(m2, 9.0 / 2.0);
    close(p2, 17.0 / 8.0);
    let energy = |h: f64, mass: f64| h + q2 / (2.0 * mass.powi(2));
    close(energy(upstream, m1) - energy(downstream, m2), 347.0 / 432.0);
}
