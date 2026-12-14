use soil_sph_core::soil_sph_constitutive::{mu_of_i, MaterialParams};

const MATERIAL: MaterialParams = MaterialParams {
    mu_s: 0.25,
    mu_2: 0.75,
    i0: 1.0,
    d: 1.0,
    rho_s: 1.0,
    rho_c: 0.6,
    k_bulk: 1.0,
    g_shear: 1.0,
    restitution: 0.7,
};

fn shear_rate(pressure: f64, ratio: f64) -> f64 {
    if ratio <= mu_of_i(0.0, &MATERIAL) {
        return 0.0;
    }

    let (mut low, mut high) = (0.0, 2.0);
    assert!(mu_of_i(high, &MATERIAL) > ratio);
    for _ in 0..60 {
        let mid = (low + high) * 0.5;
        if mu_of_i(mid, &MATERIAL) < ratio {
            low = mid;
        } else {
            high = mid;
        }
    }
    let inertial_number = (low + high) * 0.5;
    inertial_number * (pressure / MATERIAL.rho_s).sqrt() / MATERIAL.d
}

#[test]
fn no_slip_incline_surface_speed_and_discharge() {
    // Four-point Gauss-Legendre nodes and weights mapped to t in [0, 1].
    let quadrature = [
        (0.06943184420297371, 0.17392742256872692),
        (0.33000947820757187, 0.32607257743127305),
        (0.6699905217924281, 0.32607257743127305),
        (0.9305681557970262, 0.17392742256872692),
    ];
    let mut speed = 0.0;
    let mut discharge = 0.0;
    for (t, weight) in quadrature {
        let z = t * t;
        let du = weight * 2.0 * t * shear_rate(z, 0.5);
        speed += du;
        discharge += z * du;
    }
    assert!((speed - 2.0 / 3.0).abs() < 1e-11, "speed = {speed}");
    assert!(
        (discharge - 2.0 / 5.0).abs() < 1e-11,
        "discharge = {discharge}"
    );
}

#[test]
fn constant_pressure_yield_boundary_and_velocity_contrast() {
    let rate = |y: f64| shear_rate(1.0, y / 2.0);
    let (mut low, mut high) = (0.0, 1.0);
    for _ in 0..50 {
        let mid = (low + high) * 0.5;
        if rate(mid) > 0.0 {
            high = mid;
        } else {
            low = mid;
        }
    }
    let boundary = (low + high) * 0.5;
    assert!((boundary - 0.5).abs() < 1e-12, "boundary = {boundary}");

    const PANELS: u32 = 1024;
    for k in 0..=PANELS {
        let y = 0.5 * f64::from(k) / f64::from(PANELS);
        assert_eq!(rate(y), 0.0, "flow below or at yield at y = {y}");
    }

    let h = (1.0 - boundary) / f64::from(PANELS);
    let mut sum = rate(boundary) + rate(1.0);
    for k in 1..PANELS {
        let weight = if k % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * rate(boundary + f64::from(k) * h);
    }
    let contrast = sum * h / 3.0;
    assert!(
        (contrast - (std::f64::consts::LN_2 - 0.5)).abs() < 1e-11,
        "contrast = {contrast}"
    );
}
