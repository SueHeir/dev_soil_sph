use soil_sph_core::soil_sph_constitutive::{
    kt_conductivity, kt_cooling_rate, kt_pressure, kt_shear_viscosity, MaterialParams,
};

fn material() -> MaterialParams {
    MaterialParams {
        rho_s: 5.0,
        d: 1.0,
        restitution: 0.9,
        ..MaterialParams::glass_beads_v0()
    }
}

#[test]
fn transverse_mode_decays_relative_to_thermal_speed() {
    let p = material();
    let rho = 1.0;
    let k = 0.48;
    let steps = 2048;
    let dt = (2.0 / 0.3014888087083321) / f64::from(steps);
    let rates = |temp: f64, u: f64| {
        (
            kt_cooling_rate(rho, temp, &p),
            -k * k * kt_shear_viscosity(rho, temp, &p) * u / rho,
        )
    };

    let (mut temp, mut u) = (1.0, 1.0);
    for _ in 0..steps {
        let (t1, u1) = rates(temp, u);
        let (t2, u2) = rates(temp + dt * t1 / 2.0, u + dt * u1 / 2.0);
        let (t3, u3) = rates(temp + dt * t2 / 2.0, u + dt * u2 / 2.0);
        let (t4, u4) = rates(temp + dt * t3, u + dt * u3);
        temp += dt * (t1 + 2.0 * t2 + 2.0 * t3 + t4) / 6.0;
        u += dt * (u1 + 2.0 * u2 + 2.0 * u3 + u4) / 6.0;
        assert!(temp.is_finite() && u.is_finite());
    }

    assert!((temp - 0.25).abs() <= 2e-11, "T = {temp}");
    assert!((u - 0.36465199712464513).abs() <= 2e-11, "u = {u}");
    let scaled = u / temp.sqrt();
    assert!(scaled.is_finite() && scaled < 1.0, "u/sqrt(T) = {scaled}");
}

#[test]
fn isobaric_temperature_mode_has_neutral_wavenumber() {
    let p = material();
    let rho = 1.0;
    let h = 1e-5;
    let a = |r| -kt_cooling_rate(r, 1.0, &p);
    let pressure = |r| kt_pressure(r, 1.0, &p);
    let da = (a(rho + h) - a(rho - h)) / (2.0 * h);
    let dp = (pressure(rho + h) - pressure(rho - h)) / (2.0 * h);
    let chi = 2.0 * kt_conductivity(rho, 1.0, &p) / 3.0;
    assert!(da.is_finite() && dp.is_finite() && dp != 0.0 && chi.is_finite());

    let residual = |k: f64| {
        let value = da * pressure(rho) / dp - a(rho) / 2.0 - chi * k * k;
        assert!(value.is_finite(), "residual at k = {k}: {value}");
        value
    };
    let (mut lo, mut hi) = (0.15, 0.3);
    assert!(residual(lo) > 0.0);
    assert!(residual(hi) < 0.0);
    for _ in 0..48 {
        let mid = (lo + hi) / 2.0;
        if residual(mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let root = (lo + hi) / 2.0;
    assert!(
        root.is_finite() && (root - 0.19492286119473773).abs() <= 2e-9,
        "k = {root}"
    );
}
