use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_density_from_pressure, tait_dp_drho, tait_pressure, NewtonianFluidParams,
};

#[track_caller]
fn check(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-10,
        "actual={actual}, expected={expected}, absolute error={error:e}"
    );
}

#[test]
fn harris_sheet_total_pressure_and_gas_integral() {
    let fluid = NewtonianFluidParams {
        rho_0: 1.0,
        c_0: 1.0,
        gamma: 2.0,
        p_background: 0.5,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(1.0)
    };

    const PANELS: usize = 4096;
    let h = 4.0 / PANELS as f64;
    let mut sum = 0.0;
    for i in 0..=PANELS {
        let x = -2.0 + i as f64 * h;
        let gas = tait_pressure(x.cosh().recip(), &fluid);
        check(gas + 0.5 * x.tanh().powi(2), 0.5);

        let weight = match i {
            0 | PANELS => 1.0,
            _ if i % 2 == 1 => 4.0,
            _ => 2.0,
        };
        sum += weight * gas;
    }
    check(h * sum / 3.0, 2.0_f64.tanh());
}

#[test]
fn bennett_pinch_density_and_radial_force_balance() {
    let fluid = NewtonianFluidParams {
        rho_0: 1.0,
        c_0: 2.0,
        gamma: 4.0,
        p_background: 1.0,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(2.0)
    };

    for i in 1..=96 {
        let r = f64::from(i) / 32.0;
        let q = 1.0 + r * r;
        let rho = tait_density_from_pressure(q.powi(-2), &fluid);
        check(rho, q.sqrt().recip());

        let drho_dr = -r / q.powf(1.5);
        let dp_dr = tait_dp_drho(rho, &fluid) * drho_dr;
        let b = std::f64::consts::SQRT_2 * r / q;
        let db_dr = std::f64::consts::SQRT_2 * (1.0 - r * r) / q.powi(2);
        check(dp_dr, -b * db_dr - b * b / r);
    }
}
