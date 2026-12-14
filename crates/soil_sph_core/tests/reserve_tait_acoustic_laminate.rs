use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_density_from_pressure, tait_dp_drho, NewtonianFluidParams,
};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, LN_2, PI, SQRT_2};

fn fluid(rho_0: f64, c_0: f64, gamma: f64) -> NewtonianFluidParams {
    NewtonianFluidParams {
        rho_0,
        c_0,
        gamma,
        mu: 0.0,
        delta_sph: 0.0,
        p_background: 0.0,
        clamp_negative_pressure: false,
        no_slip_walls: false,
    }
}

fn assert_close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-11,
        "got {actual}, expected {expected}"
    );
}

#[test]
fn bilayer_first_stop_band_edges_and_center_attenuation() {
    let layers = [(1.0, 1.0, 2.0), (4.0, 0.5, 1.0)].map(|(rho_0, c_0, length)| {
        let params = fluid(rho_0, c_0, 3.0);
        let rho = tait_density_from_pressure(7.0 / 3.0, &params);
        let c = params.sound_speed_at(rho);
        (length / c, rho * c)
    });
    let half_trace = |omega: f64| {
        let [a, b] = layers.map(|(travel_time, z)| {
            let (sin, cos) = (omega * travel_time).sin_cos();
            [[cos, z * sin], [-sin / z, cos]]
        });
        let m00 = a[0][0] * b[0][0] + a[0][1] * b[1][0];
        let m11 = a[1][0] * b[0][1] + a[1][1] * b[1][1];
        0.5 * (m00 + m11)
    };
    let edge = |mut outside: f64, mut inside: f64| {
        assert!(half_trace(outside) > -1.0 && half_trace(inside) < -1.0);
        for _ in 0..52 {
            let mid = 0.5 * (outside + inside);
            if half_trace(mid) < -1.0 {
                inside = mid;
            } else {
                outside = mid;
            }
        }
        0.5 * (outside + inside)
    };

    let lower = (8.0_f64 / 9.0).sqrt().asin();
    assert_close(edge(0.0, FRAC_PI_2), lower);
    assert_close(edge(PI, FRAC_PI_2), PI - lower);
    assert_close((-half_trace(FRAC_PI_2)).acosh(), LN_2);
}

#[test]
fn terminated_layer_reflected_power() {
    let params = fluid(1.0, 1.0, 2.0);
    let rho = tait_density_from_pressure(1.5, &params);
    let c = tait_dp_drho(rho, &params).sqrt();
    let z = rho * c;
    let load = 8.0;
    let incident = 1.0;

    for (omega, expected) in [(FRAC_PI_2, 0.0), (FRAC_PI_4, 49.0 / 113.0)] {
        let (sin, cos) = (omega * SQRT_2 / c).sin_cos();
        // Propagate unit load velocity and divide input pressure by velocity using the conjugate.
        let (p_re, p_im) = (load * cos, z * sin);
        let (u_re, u_im) = (cos, load * sin / z);
        let u_norm_sq = u_re * u_re + u_im * u_im;
        let zin_re = (p_re * u_re + p_im * u_im) / u_norm_sq;
        let zin_im = (p_im * u_re - p_re * u_im) / u_norm_sq;
        let power = ((zin_re - incident).powi(2) + zin_im.powi(2))
            / ((zin_re + incident).powi(2) + zin_im.powi(2));
        assert_close(power, expected);
    }
}
