use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_4};

const PANELS: usize = 512;

fn simpson<const N: usize>(a: f64, b: f64, f: impl Fn(f64) -> [f64; N]) -> [f64; N] {
    let step = (b - a) / PANELS as f64;
    let mut sum = [0.0; N];
    for i in 0..=PANELS {
        let weight = match i {
            0 | PANELS => 1.0,
            _ if i % 2 == 0 => 2.0,
            _ => 4.0,
        };
        let x = if i == PANELS { b } else { a + i as f64 * step };
        for (total, value) in sum.iter_mut().zip(f(x)) {
            *total += weight * value;
        }
    }
    sum.map(|s| s * step / 3.0)
}

// Reference fluxes and amplitudes use cosine moments of 7/π (1-r)^4 (1+4r).
#[test]
fn blocked_flux_along_shadow_rays() {
    for (d, expected) in [(0.25, 0.2480783265315511), (0.5, 0.3897099939708877)] {
        let [flux] = simpson(-FRAC_PI_2, FRAC_PI_2, |theta| {
            if theta.abs() == FRAC_PI_2 {
                return [0.0];
            }
            simpson(0.0, 2.0 * d * theta.cos(), |r| [Kernel::Dim2.w(r, 0.5) * r])
        });
        assert!(
            flux.is_finite() && (flux - expected).abs() <= 1e-9,
            "d={d}: blocked flux {flux}, expected {expected}"
        );
    }
}

#[test]
fn unnormalized_visible_stokes_on_rings() {
    for (d, amplitude) in [(0.25, 0.010057796345832324), (0.5, 0.01758866855775155)] {
        for beta in [0.0, FRAC_PI_4, FRAC_PI_3] {
            // Full rings outside r = 2d have zero net Stokes vector.
            let [q, u] = simpson(0.0, FRAC_PI_2, |angle| {
                if angle == 0.0 || angle == FRAC_PI_2 {
                    return [0.0; 2];
                }
                let r = 2.0 * d * angle.sin();
                let jacobian = r * 2.0 * d * angle.cos();
                let scale = -Kernel::Dim2.w(r, 0.5) * r * r * jacobian;
                simpson(
                    beta + FRAC_PI_2 - angle,
                    beta + 3.0 * FRAC_PI_2 + angle,
                    |phi| {
                        let (sin, cos) = (2.0 * phi).sin_cos();
                        [scale * cos, scale * sin]
                    },
                )
            });
            let (sin, cos) = (2.0 * beta).sin_cos();
            for (name, actual, expected) in [("Q", q, amplitude * cos), ("U", u, amplitude * sin)] {
                assert!(
                    actual.is_finite() && (actual - expected).abs() <= 1e-9,
                    "d={d}, beta={beta}: {name}={actual}, expected {expected}"
                );
            }
        }
    }
}
