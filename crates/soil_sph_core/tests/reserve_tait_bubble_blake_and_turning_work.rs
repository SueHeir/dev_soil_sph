use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_dp_drho, tait_pressure, NewtonianFluidParams,
};

fn gas(gamma: f64, p0: f64) -> NewtonianFluidParams {
    NewtonianFluidParams {
        rho_0: 1.0,
        gamma,
        c_0: (gamma * p0).sqrt(),
        p_background: p0,
        clamp_negative_pressure: false,
        mu: 0.0,
        delta_sph: 0.0,
        no_slip_walls: false,
    }
}

fn check(actual: f64, expected: f64) {
    assert!(
        actual.is_finite() && (actual - expected).abs() <= 1e-10,
        "expected {expected}, got {actual}"
    );
}

fn bisect_rising(mut lo: f64, mut hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    let left = f(lo);
    let right = f(hi);
    assert!(left.is_finite() && left < 0.0, "f({lo}) = {left}");
    assert!(right.is_finite() && right > 0.0, "f({hi}) = {right}");
    for _ in 0..48 {
        let mid = (lo + hi) / 2.0;
        let value = f(mid);
        assert!(value.is_finite(), "f({mid}) = {value}");
        if value < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

#[test]
fn blake_minimum_of_external_equilibrium_pressure() {
    let params = gas(4.0 / 3.0, 1.0);
    let twice_sigma = 0.5;
    let slope = |r: f64| {
        let rho = r.powi(-3);
        tait_dp_drho(rho, &params) * (-3.0 * rho / r) + twice_sigma / r.powi(2)
    };

    // The exact equilibrium curve r^-4 - 1/(2r) has its minimum at r^3 = 8.
    let radius = bisect_rising(1.0, 4.0, slope);
    check(radius, 2.0);
    check(slope(radius), 0.0);
    let before = slope(radius - 0.01);
    let after = slope(radius + 0.01);
    assert!(before.is_finite() && before < 0.0);
    assert!(after.is_finite() && after > 0.0);
    let pressure = tait_pressure(radius.powi(-3), &params) - twice_sigma / radius;
    check(pressure, -3.0 / 16.0);
}

#[test]
fn radial_work_at_first_expansion_turning_point() {
    let params = gas(5.0 / 3.0, 2.0);
    let integrand = |r: f64| r.powi(2) * (tait_pressure(r.powi(-3), &params) - 1.0 / r - 1.0);
    let work = |radius: f64| {
        const PANELS: u32 = 4096;
        let h = (radius - 1.0) / f64::from(PANELS);
        let mut sum = integrand(1.0) + integrand(radius);
        for i in 1..PANELS {
            let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
            sum += weight * integrand(1.0 + f64::from(i) * h);
        }
        sum * h / 3.0
    };

    // For r > 1, 2/r^3 - r - r^2 < 0, so the expansion zero is unique.
    // [-1/r^2 - r^2/2 - r^3/3] from 1 to 2 gives -37/12.
    check(work(2.0), -37.0 / 12.0);
    let kinetic_energy = |r| 37.0 / 12.0 + work(r);
    let radius = bisect_rising(1.5, 2.5, |r| -kinetic_energy(r));
    check(radius, 2.0);
    check(kinetic_energy(radius), 0.0);
}
