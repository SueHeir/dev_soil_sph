use soil_sph_core::prelude::{tait_density_from_pressure, tait_pressure, NewtonianFluidParams};

#[test]
fn background_offset_translates_pressure_and_preserves_density() {
    let fluid = NewtonianFluidParams {
        p_background: 1_000.0,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(14.0)
    };
    let offset = 3_000.0;
    let shifted = NewtonianFluidParams {
        p_background: fluid.p_background + offset,
        ..fluid
    };

    // B = 28,000 Pa. Form the seventh-power difference in exact integer arithmetic.
    for n in [99_i64, 101] {
        let rho = (10 * n) as f64;
        let gauge = 28_000.0 * (n.pow(7) - 100_i64.pow(7)) as f64 / 1.0e14;
        let expected = 1_000.0 + gauge;
        let p = tait_pressure(rho, &fluid);
        let translated = tait_pressure(rho, &shifted);
        assert!((p - expected).abs() < 1.0e-10, "rho={rho}, p={p}");
        assert!(
            (translated - p - offset).abs() < 1.0e-10,
            "rho={rho}, translated={translated}"
        );
        for (pressure, params) in [(expected, &fluid), (expected + offset, &shifted)] {
            let recovered = tait_density_from_pressure(pressure, params);
            assert!(
                (recovered - rho).abs() < 1.0e-12,
                "rho={rho}, recovered={recovered}"
            );
        }
    }
}

#[test]
fn clamp_starts_at_zero_total_pressure_below_rest_density() {
    // With gamma = 2 and c_0² = rho_0, total pressure is (rho² - 1016²) / 2.
    let fluid = NewtonianFluidParams {
        rho_0: 1024.0,
        gamma: 2.0,
        p_background: 8160.0,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(32.0)
    };
    let clamped = NewtonianFluidParams {
        clamp_negative_pressure: true,
        ..fluid
    };

    for (rho, raw, clipped) in [
        (1015.0, -1015.5, 0.0),
        (1016.0, 0.0, 0.0),
        (1017.0, 1016.5, 1016.5),
    ] {
        assert_eq!(tait_pressure(rho, &fluid), raw, "rho={rho}");
        assert_eq!(tait_pressure(rho, &clamped), clipped, "rho={rho}");
    }
}
