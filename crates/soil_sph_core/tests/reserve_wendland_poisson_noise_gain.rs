use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

fn shells(h: f64) -> impl Iterator<Item = (f64, f64)> {
    // Positive nodes and weights of the symmetric eight-point Gauss–Legendre rule.
    const HALF: [(f64, f64); 4] = [
        (0.183_434_642_495_649_8, 0.362_683_783_378_362),
        (0.525_532_409_916_329, 0.313_706_645_877_887_3),
        (0.796_666_477_413_626_7, 0.222_381_034_453_374_48),
        (0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
    ];
    HALF.into_iter().flat_map(move |(x, weight)| {
        [-x, x].map(|node| {
            let r = h * (1.0 + node);
            (r, 4.0 * PI * r * r * h * weight)
        })
    })
}

fn check_gain(label: &str, h: f64, actual: f64, expected: f64) {
    let relative_error = (actual - expected).abs() / expected;
    assert!(
        relative_error <= 1e-12,
        "{label} at h={h}: got {actual}, expected {expected}, relative error {relative_error:e}"
    );
}

#[test]
fn unit_poisson_density_variance() {
    for h in [0.5, 1.0, 2.0] {
        let variance = shells(h)
            .map(|(r, dv)| dv * Kernel::Dim3.w(r, h).powi(2))
            .sum();
        check_gain("density", h, variance, 49.0 / (104.0 * PI * h.powi(3)));
    }
}

#[test]
fn unit_poisson_gradient_variance_total_and_per_component() {
    for h in [0.5, 1.0, 2.0] {
        let mut total = 0.0;
        let mut components = [0.0; 3];
        for (r, dv) in shells(h) {
            total += dv * Kernel::Dim3.dw_dr(r, h).powi(2);
            for axis in 0..3 {
                for offset in [-r, r] {
                    let mut dx = [0.0; 3];
                    dx[axis] = offset;
                    let gradient = Kernel::Dim3.grad_w(dx, h);
                    for (variance, g) in components.iter_mut().zip(gradient) {
                        *variance += dv * g.powi(2) / 6.0;
                    }
                }
            }
        }
        let expected = 105.0 / (44.0 * PI * h.powi(5));
        check_gain("total gradient", h, total, expected);
        for (label, variance) in ["gradient x", "gradient y", "gradient z"]
            .into_iter()
            .zip(components)
        {
            check_gain(label, h, variance, expected / 3.0);
        }
    }
}
