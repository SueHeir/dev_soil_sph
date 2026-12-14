use soil_sph_core::soil_sph_constitutive::{update_stress, MaterialParams, StressOut};

const H: f64 = 1.0 / 65536.0;
const XY: usize = 3;
const XZ: usize = 4;

fn returned(xy: f64, xz: f64) -> StressOut {
    let params = MaterialParams {
        rho_c: 1.0,
        rho_s: 4.0,
        k_bulk: 8.0,
        g_shear: 2.0,
        d: 0.5,
        i0: 0.5,
        mu_s: 0.25,
        mu_2: 0.75,
        restitution: 0.7,
    };
    let old = [0.0, 0.0, 0.0, xy, xz, 0.0];
    update_stress(&old, &[0.0; 9], 1.5, 1.0, &params)
}

// At p = 4, I/I0 = gamma_dot_p, so t = 1 + 2 gamma_dot_p/(1 + gamma_dot_p).
// Thus x = t + 2(t - 1)/(3 - t), and dt/dx is the reciprocal of dx/dt.
fn plastic_slope(t: f64) -> f64 {
    1.0 / (1.0 + 4.0 / (3.0 - t).powi(2))
}

fn check_slope(label: &str, actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-8,
        "{label}: got {actual}, expected {expected}"
    );
}

#[test]
fn plastic_return_has_radial_and_transverse_eigentangents() {
    let base = returned(4.0, 0.0);
    assert!((base.dev_stress[XY] - 2.0).abs() <= 1e-13);
    assert!((base.gamma_dot_p - 1.0).abs() <= 1e-13);

    let central = |dx, dz| {
        let plus = returned(4.0 + dx, dz).dev_stress;
        let minus = returned(4.0 - dx, -dz).dev_stress;
        [XY, XZ].map(|i| (plus[i] - minus[i]) / (2.0 * H))
    };
    let [radial, xz_from_xy] = central(H, 0.0);
    let [xy_from_xz, transverse] = central(0.0, H);
    check_slope("radial", radial, plastic_slope(2.0));
    check_slope("transverse", transverse, 2.0 / 4.0);
    check_slope("xz from xy", xz_from_xy, 0.0);
    check_slope("xy from xz", xy_from_xz, 0.0);
}

#[test]
fn yield_has_distinct_elastic_and_plastic_slopes() {
    let base = returned(1.0, 0.0);
    assert_eq!(base.gamma_dot_p, 0.0);
    let xy = |offset| returned(1.0 + offset, 0.0).dev_stress[XY];
    let slope =
        |step: f64| (-3.0 * base.dev_stress[XY] + 4.0 * xy(step) - xy(2.0 * step)) / (2.0 * step);
    check_slope("elastic", slope(-H), 1.0);
    check_slope("plastic", slope(H), plastic_slope(1.0));
}
