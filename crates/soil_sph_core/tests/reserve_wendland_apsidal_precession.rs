use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

fn gauss4(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let mid = (a + b) / 2.0;
    let half = (b - a) / 2.0;
    let pair = |x: f64| f(mid - half * x) + f(mid + half * x);
    half * (0.6521451548625461 * pair(0.3399810435848563)
        + 0.3478548451374538 * pair(0.8611363115940526))
}

#[test]
fn circular_and_epicyclic_frequencies_from_density() {
    let kernel = Kernel::Dim3;
    for (r, expected_omega, expected_kappa) in [
        (0.5, 1.151436348246181, 2.155938609761999),
        (1.0, 0.831508418478129, 1.294519698575499),
        (1.5, 0.538439404378524, 0.609875595664804),
    ] {
        let mass = 4.0 * PI * gauss4(0.0, r, |s| s * s * kernel.w(s, 1.0));
        let omega_sq = mass / r.powi(3);
        let omega = omega_sq.sqrt();
        let kappa = (omega_sq + 4.0 * PI * kernel.w(r, 1.0)).sqrt();
        assert!(
            (omega - expected_omega).abs() <= 2e-12,
            "r={r}, omega={omega}"
        );
        assert!(
            (kappa - expected_kappa).abs() <= 2e-12,
            "r={r}, kappa={kappa}"
        );
    }
}

#[test]
fn radial_period_and_azimuth_from_density_gradient() {
    let energy = -76717.0 / 131072.0;
    let l_sq: f64 = 95031.0 / 262144.0;
    let l = l_sq.sqrt();
    let density = |r| -gauss4(r, 2.0, |s| Kernel::Dim3.dw_dr(s, 1.0));
    let radial_speed_sq = |r: f64| {
        let mass = 4.0 * PI * gauss4(0.0, r, |s| s * s * density(s));
        let phi = -mass / r - 4.0 * PI * gauss4(r, 2.0, |s| s * density(s));
        2.0 * (energy - phi) - l_sq / (r * r)
    };

    for r in [0.5, 1.5] {
        let v_sq = radial_speed_sq(r);
        assert!(v_sq.abs() <= 2e-12, "turning radius {r}, v_r²={v_sq}");
    }

    let dt = PI / 64.0;
    let mut period = 0.0;
    let mut azimuth = 0.0;
    for i in 0..64 {
        let t = (f64::from(i) + 0.5) * dt;
        let r = 1.0 - 0.5 * t.cos();
        let v_sq = radial_speed_sq(r);
        assert!(v_sq > 0.0, "panel {i}, r={r}, v_r²={v_sq}");
        let dr = 0.5 * t.sin() * dt;
        let elapsed = dr / v_sq.sqrt();
        period += 2.0 * elapsed;
        azimuth += 2.0 * elapsed * l / (r * r);
    }
    assert!(
        (period - 5.287200315251962).abs() <= 2e-9,
        "period={period}"
    );
    assert!(
        (azimuth - 3.811418599607638).abs() <= 2e-9,
        "azimuth={azimuth}"
    );
}
