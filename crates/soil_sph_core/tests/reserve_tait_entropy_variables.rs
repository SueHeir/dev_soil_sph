use soil_sph_core::soil_sph_constitutive::newtonian::{tait_pressure, NewtonianFluidParams};

const FLUID: NewtonianFluidParams = NewtonianFluidParams {
    rho_0: 1.0,
    c_0: 2.0,
    gamma: 4.0,
    mu: 0.0,
    delta_sph: 0.0,
    p_background: 1.0,
    clamp_negative_pressure: false,
    no_slip_walls: false,
};

fn assert_close(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-12,
        "actual={actual}, expected={expected}, error={error}"
    );
}

#[test]
fn tadmor_identity_and_equal_state_flux() {
    let flux = |a: f64, u: f64, b: f64, w: f64| {
        let m = 3.0 * (a + b) * (a * a + b * b) / (4.0 * (a * a + a * b + b * b));
        let mean_u = (u + w) / 2.0;
        let mean_p = (tait_pressure(a, &FLUID) + tait_pressure(b, &FLUID)) / 2.0;
        (m * mean_u, m * mean_u.powi(2) + mean_p)
    };
    let v = |rho: f64, u: f64| (4.0 * rho.powi(3) / 3.0 - u * u / 2.0, u);

    for (a, u, b, w) in [(0.5, -0.75, 1.5, 1.25), (0.75, 1.25, 1.5, -0.75)] {
        let left = v(a, u);
        let right = v(b, w);
        let (mass, momentum) = flux(a, u, b, w);
        let jump = w * tait_pressure(b, &FLUID) - u * tait_pressure(a, &FLUID);
        assert_close(
            (right.0 - left.0) * mass + (right.1 - left.1) * momentum,
            jump,
        );

        for (rho, velocity) in [(a, u), (b, w)] {
            let (mass, momentum) = flux(rho, velocity, rho, velocity);
            assert_close(mass, rho * velocity);
            assert_close(momentum, rho * velocity.powi(2) + rho.powi(4));
        }
    }
}

#[test]
fn oriented_sound_speed_integral_matches_positive_relative_internal_energy() {
    for (a, b) in [(0.5, 1.5), (1.5, 0.5), (0.75, 1.5), (1.5, 0.75)] {
        let midpoint = (a + b) / 2.0;
        let half_width = (b - a) / 2.0;
        let offset = half_width / 3.0_f64.sqrt();
        let integrand = |s: f64| (b - s) * FLUID.sound_speed_at(s).powi(2) / s;
        let energy = half_width * (integrand(midpoint - offset) + integrand(midpoint + offset));
        let exact = (b - a).powi(2) * (b * b + 2.0 * a * b + 3.0 * a * a) / 3.0;
        assert!(energy > 0.0, "energy={energy} for {a} -> {b}");
        assert_close(energy, exact);
    }
}
