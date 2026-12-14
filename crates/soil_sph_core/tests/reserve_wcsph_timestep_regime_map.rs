use soil_sph_core::prelude::NewtonianFluidParams;

#[test]
fn cfl_dt_spans_three_regimes_and_both_crossovers() {
    let fluid = NewtonianFluidParams {
        rho_0: 8.0,
        mu: 8.0,
        ..NewtonianFluidParams::water(2.0)
    };
    for (h, expected) in [
        (0.5, 1.0 / 32.0),
        (1.0, 1.0 / 8.0),
        (2.0, 1.0 / 4.0),
        (4.0, 1.0 / 2.0),
        (16.0, 1.0),
    ] {
        let dt = fluid.cfl_dt(h, 1.0);
        assert!(
            dt.is_finite() && (dt - expected).abs() <= 1e-12,
            "h={h}: expected {expected}, got {dt}"
        );
    }
}

#[test]
fn inverse_bounds_bracket_target_dt_for_each_active_limit() {
    let t = 1.0 / 8.0;
    let rho_0 = 8.0;
    for (active, c_0, mu, g) in [
        ("acoustic", 4.0, 8.0, 1.0),
        ("viscous", 1.0, 32.0, 1.0),
        ("gravity", 1.0, 8.0, 8.0),
    ] {
        let fluid = NewtonianFluidParams {
            rho_0,
            mu,
            ..NewtonianFluidParams::water(c_0)
        };
        let acoustic = 4.0 * c_0 * t;
        let viscous = (8.0 * mu * t / rho_0).sqrt();
        let gravity = 16.0 * g * t * t;
        let h_min = acoustic.max(viscous).max(gravity);
        for (name, bound) in [
            ("acoustic", acoustic),
            ("viscous", viscous),
            ("gravity", gravity),
        ] {
            if name != active {
                assert!(bound < h_min, "{active}: competing {name} bound {bound}");
            }
        }

        let below = fluid.cfl_dt(0.99 * h_min, g);
        let at = fluid.cfl_dt(h_min, g);
        let above = fluid.cfl_dt(1.01 * h_min, g);
        assert!(below.is_finite() && below < t, "{active}: below={below}");
        assert!(
            at.is_finite() && (at - t).abs() <= 1e-12,
            "{active}: at={at}"
        );
        assert!(above.is_finite() && above > t, "{active}: above={above}");
    }
}
