use soil_sph_core::soil_sph_constitutive::{kt_cooling_rate, kt_pressure, MaterialParams};
use soil_sph_core::soil_sph_physics::granular_knudsen;
use std::f64::consts::PI;

#[test]
fn elastic_pressure_integrates_to_carnahan_starling_excess_free_energy_increment() {
    let mut mat = MaterialParams::glass_beads_v0();
    mat.restitution = 1.0;
    let t = 4.0;
    let integrand = |phi: f64| {
        let rho = mat.rho_s * phi;
        (kt_pressure(rho, t, &mat) / (rho * t) - 1.0) / phi
    };

    let (start, end) = (1.0 / 8.0, 1.0 / 2.0);
    let panels = 512;
    let step = (end - start) / f64::from(panels);
    let mut sum = integrand(start) + integrand(end);
    for i in 1..panels {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * integrand(start + f64::from(i) * step);
    }
    let increment = sum * step / 3.0;
    let expected = 216.0 / 49.0;
    assert!(
        (increment - expected).abs() <= 1e-10,
        "increment={increment}, expected={expected}"
    );
}

#[test]
fn inelastic_cooling_per_mean_free_path_depends_only_on_restitution() {
    for e in [0.25, 0.8] {
        let expected = 4.0 * (1.0 - e * e) / (3.0 * (2.0 * PI).sqrt());
        for phi in [0.02, 0.45] {
            for t in [0.25, 9.0] {
                let mut mat = MaterialParams::glass_beads_v0();
                mat.restitution = e;
                let rho = mat.rho_s * phi;
                let h = 7.0 * mat.d;
                let cooling = -kt_cooling_rate(rho, t, &mat) * h * granular_knudsen(rho, h, &mat)
                    / t.powf(1.5);
                assert!(
                    (cooling - expected).abs() <= 1e-13,
                    "e={e}, phi={phi}, T={t}: cooling={cooling}, expected={expected}"
                );
            }
        }
    }
}
