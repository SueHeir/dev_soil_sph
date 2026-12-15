//! Manufactured linear interfaces at unit tangential wavenumber.

use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_density_from_pressure, tait_dp_drho, NewtonianFluidParams,
};

fn fluid(rho_0: f64, c_0: f64) -> (f64, f64) {
    let mut params = NewtonianFluidParams::water(c_0);
    params.rho_0 = rho_0;
    params.gamma = 2.0;
    params.p_background = 0.5;
    params.clamp_negative_pressure = false;

    let rho = tait_density_from_pressure(8.0, &params);
    let c = tait_dp_drho(rho, &params).sqrt();
    assert!(rho.is_finite() && rho > 0.0 && c.is_finite() && c > 0.0);
    (rho, c)
}

fn assert_close(actual: f64, expected: f64) {
    assert!(
        actual.is_finite() && expected.is_finite() && (actual - expected).abs() <= 1e-10,
        "got {actual}, expected {expected}"
    );
}

#[test]
fn symmetric_vortex_sheet_growth() {
    let (_, c) = fluid(1.0, 1.0);
    for u in [1.0, 2.0, 2.6] {
        // The two streams give conjugate terms, so only the real part remains.
        let residual = |s: f64| {
            let z2_re = u * u - s * s;
            let z2_im = -2.0 * u * s;
            let a = 1.0 - z2_re / (c * c);
            let b = -z2_im / (c * c);
            let root_re = ((a.hypot(b) + a) * 0.5).sqrt();
            assert!(root_re.is_finite() && root_re > 0.0);
            let root_im = b / (2.0 * root_re);
            let value =
                (z2_re * root_re + z2_im * root_im) / (root_re * root_re + root_im * root_im);
            assert!(value.is_finite(), "U={u}, s={s}");
            value
        };

        let (mut lo, mut hi) = (0.01, 2.0);
        let left = residual(lo);
        assert!(left * residual(hi) < 0.0, "no growth bracket for U={u}");
        for _ in 0..48 {
            let mid = (lo + hi) * 0.5;
            if left * residual(mid) > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let expected = 2.0 * ((1.0 + u * u).sqrt() - 1.0 - u * u / 4.0).sqrt();
        assert_close((lo + hi) * 0.5, expected);
    }
}

#[test]
fn pressure_scattering_and_overreflection_conserve_signed_action() {
    let omega = 5.0_f64.sqrt();
    let admittance = |(rho, c): (f64, f64), u: f64| {
        let d = omega - u;
        let q = d.signum() * (d * d / (c * c) - 1.0).sqrt();
        let y = q / (rho * d * d);
        assert!(d.is_finite() && q.is_finite() && y.is_finite());
        y
    };

    let y1 = admittance(fluid(1.0, 1.0), 0.0);
    let second = fluid(4.0, 0.5);
    for (u, expected_r, expected_t) in [
        (omega - 2.0_f64.sqrt(), -1.0 / 9.0, 8.0 / 9.0),
        (omega + 2.0_f64.sqrt(), -9.0, -8.0),
    ] {
        let y2 = admittance(second, u);
        let r = (y1 - y2) / (y1 + y2);
        let t = 1.0 + r;
        assert_close(r, expected_r);
        assert_close(t, expected_t);
        assert_close(y1 * (1.0 - r), y2 * t);
        assert_close(y1 * (1.0 - r * r), y2 * t * t);
    }
}
