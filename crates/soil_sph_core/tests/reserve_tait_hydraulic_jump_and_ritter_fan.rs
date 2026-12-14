//! Shallow-water identities for the Tait EOS, not solver validation.

use soil_sph_core::soil_sph_constitutive::newtonian::{tait_pressure, NewtonianFluidParams};

fn shallow_water() -> NewtonianFluidParams {
    NewtonianFluidParams {
        rho_0: 1.0,
        gamma: 2.0,
        p_background: 0.5,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(1.0)
    }
}

#[track_caller]
fn assert_close(actual: f64, expected: f64) {
    assert!(
        actual.is_finite() && expected.is_finite() && (actual - expected).abs() < 1e-11,
        "actual={actual}, expected={expected}"
    );
}

#[test]
fn stationary_jump_preserves_momentum_flux_and_loses_head() {
    let params = shallow_water();
    let flux = |h: f64, u: f64| h * u * u + tait_pressure(h, &params);
    let head = |h: f64, u: f64| params.sound_speed_at(h).powi(2) + u * u / 2.0;

    for f in [1.5_f64, 2.0, 3.0] {
        let h = 1.0;
        let u = f;
        let downstream_h = ((1.0 + 8.0 * f * f).sqrt() - 1.0) / 2.0;
        let downstream_u = f / downstream_h;

        assert_close(flux(h, u), flux(downstream_h, downstream_u));
        assert!(u > params.sound_speed_at(h), "upstream F={f}");
        assert!(
            downstream_u < params.sound_speed_at(downstream_h),
            "downstream for F={f}"
        );
        assert_close(
            head(h, u) - head(downstream_h, downstream_u),
            (downstream_h - 1.0).powi(3) / (4.0 * downstream_h),
        );
    }
}

#[test]
fn ritter_fan_satisfies_characteristic_and_integral_balances() {
    let params = shallow_water();
    let state = |z: f64| ((2.0 - z).powi(2) / 9.0, 2.0 * (1.0 + z) / 3.0);
    let (a, b) = (-0.75, 1.5);
    let midpoint = (a + b) / 2.0;
    let half_width = (b - a) / 2.0;
    let r = (3.0_f64 / 5.0).sqrt();
    let mut mass = 0.0;
    let mut momentum = 0.0;
    for (node, weight) in [(-r, 5.0 / 9.0), (0.0, 8.0 / 9.0), (r, 5.0 / 9.0)] {
        let z = midpoint + half_width * node;
        let (h, u) = state(z);
        assert_close(u - params.sound_speed_at(h), z);
        mass += half_width * weight * h;
        momentum += half_width * weight * h * u;
    }

    let moving_flux = |z: f64| {
        let (h, u) = state(z);
        let pressure = tait_pressure(h, &params);
        // A constant pressure offset would cancel in both flux balances.
        assert_close(pressure, h * h / 2.0);
        (h * u - z * h, h * u * u + pressure - z * h * u)
    };
    let (mass_a, momentum_a) = moving_flux(a);
    let (mass_b, momentum_b) = moving_flux(b);
    assert_close(mass, mass_a - mass_b);
    assert_close(momentum, momentum_a - momentum_b);
}
