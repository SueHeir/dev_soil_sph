use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_dp_drho, tait_pressure, NewtonianFluidParams,
};
use std::f64::consts::{FRAC_PI_2, PI};

fn expansion_params() -> NewtonianFluidParams {
    NewtonianFluidParams {
        rho_0: 1.0,
        gamma: 5.0 / 3.0,
        p_background: 3.0 / 5.0,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(1.0)
    }
}

fn check(quantity: &str, t: f64, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-11,
        "{quantity} at t={t}: got {actual}, expected {expected}, absolute error {error:e}"
    );
}

#[test]
fn tait_gradient_matches_radial_acceleration() {
    let params = expansion_params();
    for t in [0.0_f64, 0.5, 2.0] {
        let a = (1.0 + 3.0 * t * t).sqrt();
        for x in [0.2_f64, 0.6, 0.9] {
            let rho = (1.0 - x * x).powf(1.5) / a.powi(3);
            let rho_r = -3.0 * x * (1.0 - x * x).sqrt() / a.powi(4);
            let acceleration = -tait_dp_drho(rho, &params) * rho_r / rho;
            check(
                &format!("acceleration at x={x}"),
                t,
                acceleration,
                3.0 * x / a.powi(3),
            );
        }
    }
}

#[test]
fn tait_energy_and_kinetic_fraction_match_beta_integrals() {
    const PANELS: u32 = 4096;
    let params = expansion_params();
    let h = FRAC_PI_2 / f64::from(PANELS);

    for t in [0.25_f64, 1.0, 3.0] {
        let a = (1.0 + 3.0 * t * t).sqrt();
        let mut kinetic = 0.0;
        let mut total = 0.0;
        for i in 0..=PANELS {
            let weight = match i {
                0 | PANELS => 1.0,
                _ if i % 2 == 0 => 2.0,
                _ => 4.0,
            };
            let (x, cos_theta) = (f64::from(i) * h).sin_cos();
            let r = a * x;
            let rho = (1.0 - x * x).powf(1.5) / a.powi(3);
            let u = 3.0 * t * x / a;
            let dv = 4.0 * PI * r * r * a * cos_theta * weight * h / 3.0;
            let kinetic_density = 0.5 * rho * u * u;
            kinetic += dv * kinetic_density;
            total += dv * (kinetic_density + 1.5 * tait_pressure(rho, &params));
        }

        // Radial moments: B(5/2, 5/2)/2 = 3π/256 and B(3/2, 7/2)/2 = 5π/256.
        check("total energy", t, total, 9.0 * PI * PI / 128.0);
        check(
            "kinetic fraction",
            t,
            kinetic / total,
            3.0 * t * t / (1.0 + 3.0 * t * t),
        );
    }
}
