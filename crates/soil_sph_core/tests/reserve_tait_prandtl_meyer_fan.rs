use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_density_from_pressure, tait_dp_drho, NewtonianFluidParams,
};

fn fluid(gamma: f64) -> NewtonianFluidParams {
    let mut params = NewtonianFluidParams::water(1.0);
    params.rho_0 = 1.0;
    params.gamma = gamma;
    params.p_background = 1.0 / gamma;
    params.clamp_negative_pressure = false;
    params
}

fn simpson(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    const PANELS: u32 = 4096;
    let h = (b - a) / f64::from(PANELS);
    let mut sum = f(a) + f(b);
    for i in 1..PANELS {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * f(a + f64::from(i) * h);
    }
    sum * h / 3.0
}

#[test]
fn gamma_two_turning_angle_matches_prandtl_meyer_characteristics() {
    fn nu(mach: f64) -> f64 {
        let x = mach * mach - 1.0;
        3.0_f64.sqrt() * (x / 3.0).sqrt().atan() - x.sqrt().atan()
    }

    let params = fluid(2.0);
    let angle = simpson(0.125, 0.5, |pressure| {
        let rho = tait_density_from_pressure(pressure, &params);
        let c2 = tait_dp_drho(rho, &params);
        let q2 = 6.0 - 2.0 * rho;
        (q2 / c2 - 1.0).sqrt() / (rho * q2)
    });

    let expected = nu(10.0_f64.sqrt()) - nu(2.0);
    let error = (angle - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-10,
        "angle={angle}, expected={expected}, error={error:e}"
    );
}

#[test]
fn gamma_three_unit_arc_mass_flux_matches_polar_continuity() {
    let params = fluid(3.0);
    let flux = simpson(2.0, 4.0, |mach| {
        let m2 = mach * mach;
        let pressure = (5.0 / (1.0 + m2)).powf(1.5) / 3.0;
        let rho = tait_density_from_pressure(pressure, &params);
        let c2 = tait_dp_drho(rho, &params);
        let q = mach * c2.sqrt();
        rho * (q * q - c2).sqrt() * 2.0 * mach / ((1.0 + m2) * (m2 - 1.0).sqrt())
    });

    // Polar continuity gives the drop in transverse rho*c: 1 - 5/17.
    let expected = 12.0 / 17.0;
    let error = (flux - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-10,
        "flux={flux}, expected={expected}, error={error:e}"
    );
}
