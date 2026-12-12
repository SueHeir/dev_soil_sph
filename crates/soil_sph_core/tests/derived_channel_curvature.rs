//! Finite-spacing force diagnostic, not a continuum convergence test.

use soil_sph_core::prelude::{morris_viscous_force, Kernel};
use std::f64::consts::PI;

const H: f64 = 0.5;
const MASS: f64 = 0.375;
const RHO: f64 = 3.0;
const MU: f64 = 0.625;

fn neighbor_forces(
    flow: usize,
    center: f64,
    spacing: f64,
    speed: impl Fn(f64) -> f64,
) -> [[f64; 3]; 2] {
    [-spacing, spacing].map(|shift| {
        let mut dx = [0.0; 3];
        dx[1 - flow] = -shift;
        let mut dv = [0.0; 3];
        dv[flow] = speed(center) - speed(center + shift);
        let grad = Kernel::Dim2.grad_w(dx, H);
        morris_viscous_force(MASS, MASS, RHO, RHO, MU, MU, dx, dv, grad, H)
    })
}

#[test]
fn linear_shear_has_opposing_forces_and_zero_net_force() {
    for flow in [0, 1] {
        let [lower, upper] = neighbor_forces(flow, 0.25, 0.125, |y| 4.0 + 1.5 * y);
        assert!(lower[flow] < 0.0 && upper[flow] > 0.0);
        for axis in 0..3 {
            assert_eq!(lower[axis] + upper[axis], 0.0);
            if axis != flow {
                assert_eq!(lower[axis], 0.0);
            }
        }
    }
}

#[test]
fn parabolic_force_tracks_curvature_under_offsets_and_axis_exchange() {
    for r in [0.125_f64, 0.625] {
        let q = r / H;
        // Differentiate the 2D Wendland polynomial with respect to r.
        let slope = -35.0 * q * (1.0 - q / 2.0).powi(3) / (4.0 * PI * H.powi(3));
        let weight =
            2.0 * MU * (MASS / RHO).powi(2) * (-r * slope) / (r.powi(2) + (0.1 * H).powi(2));
        for curvature in [-3.0, 1.5] {
            // u(y+r) + u(y-r) - 2u(y) = u'' r² exactly for a quadratic.
            let expected = weight * curvature * r.powi(2);
            for flow in [0, 1] {
                for (center, offset) in [(0.0, 0.0), (0.25, 0.0), (0.25, 8.0)] {
                    let [lower, upper] =
                        neighbor_forces(flow, center, r, |y| offset + 0.5 * curvature * y * y);
                    let net = lower[flow] + upper[flow];
                    assert!(
                        (net - expected).abs() <= 32.0 * f64::EPSILON * expected.abs(),
                        "flow={flow}, r={r}, center={center}, offset={offset}: {net} vs {expected}"
                    );
                    for axis in [1 - flow, 2] {
                        assert_eq!(lower[axis] + upper[axis], 0.0);
                    }
                }
            }
        }
    }
}
