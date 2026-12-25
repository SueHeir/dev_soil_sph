use soil_sph_core::soil_sph_constitutive::{kt_production_rate, two_branch_stress, MaterialParams};

const T: f64 = 0.04;
const TOL: f64 = 1e-10;

fn assert_close(actual: f64, expected: f64) {
    assert!(
        actual.is_finite() && expected.is_finite() && (actual - expected).abs() <= TOL,
        "actual={actual}, expected={expected}"
    );
}

#[test]
fn granular_heating_excludes_enduring_contact_work() {
    let params = MaterialParams::glass_beads_v0();
    let rho = 1600.0;
    let old = [3.0, -1.0, -2.0, 1.0, 2.0, -3.0];
    let l = [3.0, 5.0, -2.0, -1.0, -2.0, 4.0, 6.0, -2.0, 2.0];
    let stress = two_branch_stress(&old, &l, rho, T, 1e-5, &params);
    assert!(!stress.disconnected);
    assert!(stress.dev_elastic.iter().all(|x| x.is_finite()));
    assert!(stress.dev_elastic.iter().any(|&x| x != 0.0));
    assert!(stress.dev_total.iter().all(|x| x.is_finite()));

    let work = |[xx, yy, zz, xy, xz, yz]: [f64; 6]| {
        let matrix = [xx, xy, xz, xy, yy, yz, xz, yz, zz];
        matrix.iter().zip(&l).map(|(s, g)| s * g).sum::<f64>()
    };
    let collisional = std::array::from_fn(|i| stress.dev_total[i] - stress.dev_elastic[i]);
    let collisional_work = work(collisional);
    let heating = 1.5 * rho * kt_production_rate(rho, T, &l, &params);
    assert!(collisional_work > 0.0);
    assert_close(collisional_work, heating);

    let total_work = work(stress.dev_total);
    assert!(total_work.is_finite() && (total_work - heating).abs() > TOL);
}

#[test]
fn only_deviatoric_strain_produces_heat_with_dilation_and_spin() {
    let params = MaterialParams::glass_beads_v0();
    let rho = 1250.0;
    let mut l = [5.0, 2.0, -4.0, -2.0, 2.0, 1.0, 4.0, -1.0, 2.0];

    // At phi = 1/2, g0 = 6 and e = 0.7, D' = diag(2, -1, -1) gives D':D' = 6.
    let sqrt_pi = std::f64::consts::PI.sqrt();
    let eta = 0.25 * (2.04 / sqrt_pi + 10.0 * sqrt_pi * 5.08_f64.powi(2) / (96.0 * 10.2));
    assert_close(kt_production_rate(rho, T, &l, &params), 8.0 * eta / rho);

    for i in [0, 4, 8] {
        l[i] = 3.0;
    }
    assert_close(kt_production_rate(rho, T, &l, &params), 0.0);
}
