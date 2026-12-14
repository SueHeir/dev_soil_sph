use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_density_from_pressure, tait_dp_drho, NewtonianFluidParams,
};
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, SQRT_2};

fn quadratic_eos() -> NewtonianFluidParams {
    NewtonianFluidParams {
        rho_0: 1.0,
        gamma: 2.0,
        p_background: 0.5,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(1.0)
    }
}

fn check(quantity: &str, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-10,
        "{quantity}: got {actual}, expected {expected}, absolute error {error}"
    );
}

#[test]
fn barenblatt_mass_second_moment_and_darcy_speed() {
    let params = quadratic_eos();
    const N: usize = 4096;
    let dtheta = PI / N as f64;
    for t in [1.0_f64, 16.0, 81.0] {
        let radius = t.sqrt().sqrt();
        let mut mass = 0.0;
        let mut moment = 0.0;
        for i in 0..N {
            let theta = -FRAC_PI_2 + (i as f64 + 0.5) * dtheta;
            let (sin, cos) = theta.sin_cos();
            let x = radius * sin;
            let p = cos * cos / (8.0 * t.sqrt());
            let dm = tait_density_from_pressure(p, &params) * radius * cos * dtheta;
            mass += dm;
            moment += x * x * dm;
        }
        check("mass", mass, PI / 4.0);
        check("second moment", moment, PI * t.sqrt() / 16.0);

        for fraction in [0.25, 0.5, 0.75] {
            let x = radius * fraction;
            let root = (radius * radius - x * x).sqrt();
            let rho = root / (2.0 * t.sqrt());
            let rho_x = -x / (2.0 * t.sqrt() * root);
            check(
                "Darcy speed",
                -tait_dp_drho(rho, &params) * rho_x,
                x / (4.0 * t),
            );
        }
    }
}

fn simpson_unit(panels: usize, f: impl Fn(f64) -> f64) -> f64 {
    let h = 1.0 / panels as f64;
    let mut sum = f(0.0) + f(1.0);
    for i in 1..panels {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * f(i as f64 * h);
    }
    sum * h / 3.0
}

#[test]
fn absorbing_end_drainage_flux_and_half_width() {
    let params = quadratic_eos();
    // F(r)^2 = (1-r) I(r), with I(1) = p'(1).
    let scaled_flux_squared = |r: f64| {
        simpson_unit(16, |u| {
            let s = r + (1.0 - r) * u;
            s * s * tait_dp_drho(s, &params)
        })
    };
    check("outward flux", scaled_flux_squared(0.0).sqrt(), 0.5);

    let half_width = simpson_unit(2048, |v| {
        let r = 1.0 - v * v;
        // Cancel v in 2v/F(r) before evaluation, including at v = 0.
        2.0 * r * tait_dp_drho(r, &params) / scaled_flux_squared(r).sqrt()
    });

    let (mut a, mut b) = (1.0, FRAC_1_SQRT_2);
    for _ in 0..8 {
        (a, b) = ((a + b) / 2.0, (a * b).sqrt());
    }
    check("half-width", half_width, SQRT_2 * a);
}
