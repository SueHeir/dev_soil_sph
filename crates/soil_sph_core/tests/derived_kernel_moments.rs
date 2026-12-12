//! Radial quadrature diagnostic for the documented Wendland C2 polynomial.
//! With x = r/(2h), the shape expands to 1 - 10x² + 20x³ - 15x⁴ + 4x⁵.
//! Integrating it against x^(n-1) on [0,1] gives
//! I(n) = 1/n - 10/(n+2) + 20/(n+3) - 15/(n+4) + 4/(n+5).
//! Including the shell area and normalization, M_k = C_d (2h)^k I(d+k),
//! where C_2 = 14 and C_3 = 42. Thus M_0 = 1 and M_2/h² = 5/9 or 4/5.

use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

fn radial_moments(kernel: Kernel, h: f64, panels: usize) -> [f64; 2] {
    // Two-point Gauss-Legendre on each equal panel of [0, 2h].
    let half_width = h / panels as f64;
    let offset = half_width / 3.0_f64.sqrt();
    let mut mass = 0.0;
    let mut second = 0.0;
    for i in 0..panels {
        let center = (2 * i + 1) as f64 * half_width;
        for r in [center - offset, center + offset] {
            let area = match kernel {
                Kernel::Dim2 => 2.0 * PI * r,
                Kernel::Dim3 => 4.0 * PI * r * r,
            };
            let dm = half_width * area * kernel.w(r, h);
            mass += dm;
            second += r * r * dm;
        }
    }
    [mass, second]
}

fn check_refinement(kernel: Kernel, second_coefficient: f64) {
    for h in [0.125, 1.75] {
        let expected = [1.0, second_coefficient * h * h];
        let errors = |panels| {
            let moments = radial_moments(kernel, h, panels);
            [0, 1].map(|i| (moments[i] / expected[i] - 1.0).abs())
        };
        let mut previous = errors(8);
        for panels in [16, 32, 64] {
            let current = errors(panels);
            for (i, name) in ["mass", "second moment"].iter().enumerate() {
                assert!(
                    current[i] < previous[i] / 8.0,
                    "{kernel:?} h={h} {name} at {panels} panels: relative error {} -> {}",
                    previous[i],
                    current[i]
                );
            }
            previous = current;
        }
        assert!(
            previous.iter().all(|&error| error < 2e-8),
            "{kernel:?} h={h}: final relative errors [mass, second moment] = {previous:?}"
        );
    }
}

#[test]
fn radial_moments_converge_in_2d() {
    check_refinement(Kernel::Dim2, 5.0 / 9.0);
}

#[test]
fn radial_moments_converge_in_3d() {
    check_refinement(Kernel::Dim3, 4.0 / 5.0);
}
