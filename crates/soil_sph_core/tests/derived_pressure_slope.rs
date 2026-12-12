//! Local Tait EOS diagnostic only; no coupled boundary validation.

use soil_sph_core::prelude::{tait_dp_drho, tait_pressure, NewtonianFluidParams};

fn fluid() -> NewtonianFluidParams {
    NewtonianFluidParams {
        clamp_negative_pressure: false,
        p_background: 2_000.0,
        ..NewtonianFluidParams::water(40.0)
    }
}

fn centered(f: &NewtonianFluidParams, rho: f64, h: f64) -> f64 {
    (tait_pressure(rho + h, f) - tait_pressure(rho - h, f)) / (2.0 * h)
}

#[test]
fn unclamped_pressure_slope_converges_on_both_sides_of_rest() {
    let f = fluid();
    for rho in [0.95 * f.rho_0, 1.05 * f.rho_0] {
        let slope = tait_dp_drho(rho, &f);
        assert!(slope > 0.0);
        let [coarse, mid, fine] = [2.0, 1.0, 0.5].map(|h| centered(&f, rho, h));
        let errors = [coarse, mid, fine].map(|d| (d - slope).abs());
        for pair in errors.windows(2) {
            let ratio = pair[0] / pair[1];
            assert!(
                (3.99..4.01).contains(&ratio),
                "rho={rho}, errors={errors:?}"
            );
        }
        let extrapolated = (4.0 * fine - mid) / 3.0;
        assert!(
            (extrapolated - slope).abs() < 1e-10 * slope,
            "rho={rho}, slope={slope}, extrapolated={extrapolated}"
        );
    }
}

#[test]
fn background_shifts_pressure_but_not_reference_acoustics() {
    let f = fluid();
    let zero = NewtonianFluidParams {
        p_background: 0.0,
        ..f
    };
    assert_eq!(tait_pressure(f.rho_0, &f), 2_000.0);
    assert_eq!(tait_dp_drho(f.rho_0, &f), 40.0_f64.powi(2));
    for rho in [0.95 * f.rho_0, 1.05 * f.rho_0] {
        let shift = tait_pressure(rho, &f) - tait_pressure(rho, &zero);
        assert!((shift - 2_000.0).abs() < 1e-9, "rho={rho}, shift={shift}");
        assert_eq!(tait_dp_drho(rho, &f), tait_dp_drho(rho, &zero));
    }
}

#[test]
fn clipped_pressure_is_flat_but_eos_slope_remains_positive() {
    let f = fluid();
    let clipped = NewtonianFluidParams {
        clamp_negative_pressure: true,
        ..f
    };
    let rho = 0.95 * f.rho_0;
    for sample in [rho - 1.0, rho + 1.0] {
        assert!(tait_pressure(sample, &f) < 0.0);
        assert_eq!(tait_pressure(sample, &clipped), 0.0);
    }
    assert_eq!(centered(&clipped, rho, 1.0), 0.0);
    assert!(tait_dp_drho(rho, &clipped) > 0.0);
    assert_eq!(tait_dp_drho(rho, &clipped), tait_dp_drho(rho, &f));
}
