use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_dp_drho, tait_pressure, NewtonianFluidParams,
};

const GM: f64 = 1.0;

fn fluid(gamma: f64) -> NewtonianFluidParams {
    NewtonianFluidParams {
        rho_0: 1.0,
        c_0: 1.0,
        gamma,
        p_background: 1.0 / gamma,
        clamp_negative_pressure: false,
        mu: 0.0,
        delta_sph: 0.0,
        no_slip_walls: false,
    }
}

fn enthalpy(rho: f64, params: &NewtonianFluidParams) -> f64 {
    params.gamma * tait_pressure(rho, params) / ((params.gamma - 1.0) * rho)
}

fn check(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-10,
        "got {actual}, expected {expected}"
    );
}

fn bisect(mut lo: f64, mut hi: f64, residual: impl Fn(f64) -> f64) -> f64 {
    let left = residual(lo);
    assert!(left * residual(hi) < 0.0, "no sign change on [{lo}, {hi}]");
    for _ in 0..64 {
        let mid = (lo + hi) / 2.0;
        let value = residual(mid);
        assert!(value.is_finite());
        if value == 0.0 {
            return mid;
        }
        if value.is_sign_positive() == left.is_sign_positive() {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let root = (lo + hi) / 2.0;
    check(residual(root), 0.0);
    root
}

#[test]
fn sonic_radius_and_mass_flux_per_steradian_at_gamma_1_4() {
    let params = fluid(1.4);
    let rho = bisect(1.0, 20.0, |rho| {
        let c2 = tait_dp_drho(rho, &params);
        c2 / 2.0 + enthalpy(rho, &params) - 2.0 * c2 - 1.0 / (params.gamma - 1.0)
    });
    let c2 = tait_dp_drho(rho, &params);
    let radius = GM / (2.0 * c2);
    check(radius, 1.0 / 5.0);
    check(radius * radius * rho * c2.sqrt(), 5.0 / 8.0);
}

#[test]
fn accreting_branch_crosses_sonic_speed_at_gamma_1_5() {
    let params = fluid(1.5);
    let sonic_radius = 1.0 / 4.0;
    let sonic_speed = 2.0_f64.sqrt();
    let flux = 1.0 / 2.0;
    let speed = |offset: f64| {
        let r = sonic_radius * offset.exp();
        let density = |u: f64| flux / (r * r * u);
        let residual = |u: f64| u * u / 2.0 + enthalpy(density(u), &params) - GM / r - 2.0;
        let minimum = (flux / (r * r)).powf(1.0 / 5.0);
        let slow = bisect(minimum / 2.0, minimum, residual);
        let fast = bisect(minimum, 2.0 * minimum, residual);
        assert!(slow < params.sound_speed_at(density(slow)));
        assert!(fast > params.sound_speed_at(density(fast)));

        let u = if r > sonic_radius { slow } else { fast };
        check(u * (2.0 + 1.0 / r - u * u / 2.0).powi(2), 2.0 / (r * r));
        u
    };
    let outer = speed(0.01);
    let inner = speed(-0.01);
    assert!(
        outer < sonic_speed && sonic_speed < inner,
        "outer={outer}, inner={inner}"
    );
}
