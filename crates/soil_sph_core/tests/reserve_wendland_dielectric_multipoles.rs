use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

const A: f64 = 21.0 / (16.0 * PI);

fn rk4<const N: usize>(mut state: [f64; N], rhs: impl Fn(f64, [f64; N]) -> [f64; N]) -> [f64; N] {
    const STEPS: u32 = 16_384;
    let dt = 12.0 / f64::from(STEPS);
    for step in 0..STEPS {
        let t = -12.0 + f64::from(step) * dt;
        let shift = |slope: [f64; N], h: f64| std::array::from_fn(|i| state[i] + h * slope[i]);
        let k1 = rhs(t, state);
        let k2 = rhs(t + dt / 2.0, shift(k1, dt / 2.0));
        let k3 = rhs(t + dt / 2.0, shift(k2, dt / 2.0));
        let k4 = rhs(t + dt, shift(k3, dt));
        for i in 0..N {
            state[i] += dt * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) / 6.0;
        }
    }
    state
}

#[test]
fn dipole_flux_admittance_matches_exterior_scattering() {
    let [y] = rk4([4.0], |t, [y]| {
        let r = 2.0 * t.exp();
        let epsilon = 1.0 + 3.0 * Kernel::Dim3.w(r, 1.0) / A;
        [2.0 * epsilon - y - y * y / epsilon]
    });

    let scattered = (1.0 - y) / (2.0 + y);
    let expected = -0.055_190_602_131_046_4;
    assert!(
        (scattered - expected).abs() <= 2e-11,
        "scattered = {scattered}"
    );
}

#[test]
fn quadrupole_source_matches_reference_and_exterior_green_identity() {
    let k = -0.75;
    let [u, v, source] = rk4([1.0, 2.0, 0.0], |t, [u, v, _]| {
        let r = 2.0 * t.exp();
        let epsilon = 1.0 + k * Kernel::Dim3.w(r, 1.0) / A;
        let d = k * Kernel::Dim3.dw_dr(r, 1.0) / A;
        [
            v,
            6.0 * u - (1.0 + r * d / epsilon) * v,
            -r.powi(4) * d * v / epsilon,
        ]
    });

    let induced = source / u;
    let expected = -0.303_633_003_636;
    let exterior = 8.0 * (v / u - 2.0);
    assert!((induced - expected).abs() <= 5e-10, "S/u = {induced}");
    assert!(
        (induced - exterior).abs() <= 2e-10,
        "S/u = {induced}, exterior = {exterior}"
    );
}
