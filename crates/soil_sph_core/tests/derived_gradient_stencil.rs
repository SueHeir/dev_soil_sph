use soil_sph_core::prelude::Kernel;
use std::f64::consts::PI;

const H: f64 = 0.8;
const K: Kernel = Kernel::Dim3;
// Displacements x_i - x_j on the positive-x half of a mirrored stencil.
const HALF: [[f64; 3]; 3] = [
    [0.32, -0.24, 0.18],
    [0.51, 0.43, -0.36],
    [0.85, -0.62, -0.45],
];

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[test]
fn oblique_projections_match_centered_weight_differences() {
    let step = H * 1e-5;
    for dx in HALF {
        let r = dot(dx, dx).sqrt();
        assert!(r > step && r + step < K.support_radius(H));
        for direction in [[2., -1., 2.], [1., 2., -2.], [2., 2., 1.]] {
            let unit = direction.map(|v| v / 3.);
            let weight = |s: f64| {
                let shifted = std::array::from_fn(|i| dx[i] + s * unit[i]);
                K.w(dot(shifted, shifted).sqrt(), H)
            };
            let expected = (weight(step) - weight(-step)) / (2. * step);
            let actual = dot(K.grad_w(dx, H), unit);
            assert!(
                (actual - expected).abs() < 1e-9,
                "dx={dx:?}, direction={unit:?}: projected={actual}, centered={expected}"
            );
        }
    }
}

#[test]
fn mirrored_pair_gradients_cancel_componentwise() {
    for dx in HALF {
        let a = K.grad_w(dx, H);
        let b = K.grad_w(dx.map(|v| -v), H);
        assert!(dot(a, dx) < 0., "expected inward gradient at {dx:?}");
        for i in 0..3 {
            assert!(
                (a[i] + b[i]).abs() < 1e-14,
                "dx={dx:?}, axis={i}: {a:?} + {b:?}"
            );
        }
    }
}

#[test]
fn one_sided_residual_is_negative_of_missing_contribution() {
    let mut retained = [0.; 3];
    let mut missing = [0.; 3];
    for dx in HALF {
        let gradient = K.grad_w(dx, H);
        let omitted = dx.map(|v| -v);
        let r = dot(omitted, omitted).sqrt();
        // Radial derivative of the documented 3D Wendland C2 polynomial.
        let q = r / H;
        let slope = -105. * q * (1. - q / 2.).powi(3) / (16. * PI * H.powi(4));
        for i in 0..3 {
            retained[i] += gradient[i];
            missing[i] += slope * omitted[i] / r;
        }
    }
    assert!(missing[0] > 0.1);
    for i in 0..3 {
        assert!(
            (retained[i] + missing[i]).abs() < 1e-13,
            "axis={i}: retained={retained:?}, missing={missing:?}"
        );
    }
}
