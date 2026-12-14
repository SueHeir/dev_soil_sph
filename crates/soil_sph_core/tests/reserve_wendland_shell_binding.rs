use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

fn gauss_legendre_10(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    const POSITIVE_NODES_AND_WEIGHTS: [(f64, f64); 5] = [
        (0.14887433898163122, 0.29552422471475287),
        (0.4333953941292472, 0.26926671930999635),
        (0.6794095682990244, 0.21908636251598204),
        (0.8650633666889845, 0.1494513491505806),
        (0.9739065285171717, 0.06667134430868814),
    ];
    let mid = (a + b) * 0.5;
    let half = (b - a) * 0.5;
    let mut sum = 0.0;
    for (node, weight) in POSITIVE_NODES_AND_WEIGHTS {
        let offset = half * node;
        sum += weight * (f(mid - offset) + f(mid + offset));
    }
    half * sum
}

#[test]
fn shell_potential_matches_exact_values() {
    let kernel = Kernel::Dim3;
    for (r, expected) in [
        (0.5, 42937.0 / 32768.0),
        (1.0, 243.0 / 256.0),
        (1.5, 21819.0 / 32768.0),
        (2.0, 0.5),
    ] {
        let mass = 4.0 * PI * gauss_legendre_10(0.0, r, |s| s * s * kernel.w(s, 1.0));
        let outer = 4.0 * PI * gauss_legendre_10(r, 2.0, |s| s * kernel.w(s, 1.0));
        let potential = mass / r + outer;
        let error = (potential - expected).abs();
        assert!(
            error.is_finite() && error <= 1e-12,
            "r={r}: potential={potential}, expected={expected}, error={error:e}"
        );
    }
}

#[test]
fn derivative_based_field_energy_matches_binding_coefficient() {
    let kernel = Kernel::Dim3;
    let interior = 0.5
        * gauss_legendre_10(0.0, 2.0, |r| {
            let moment = gauss_legendre_10(0.0, r, |s| s.powi(3) * kernel.dw_dr(s, 1.0));
            let mass = (4.0 * PI / 3.0) * (r.powi(3) * kernel.w(r, 1.0) - moment);
            (mass / r).powi(2)
        });
    let exterior = 1.0 / 4.0;
    let binding = interior + exterior;
    let expected = 384.0 / 715.0;
    let error = (binding - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-12,
        "binding={binding}, expected={expected}, error={error:e}"
    );
}
