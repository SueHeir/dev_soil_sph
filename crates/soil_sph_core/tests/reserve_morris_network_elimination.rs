use soil_sph_core::prelude::{morris_viscous_force, Kernel};
use std::f64::consts::PI;

type Vector = [f64; 3];
const R: f64 = 1.5;
const H: f64 = 1.0;
const MU: [f64; 4] = [1.0, 2.0, 4.0, 8.0];

fn edge_scale() -> f64 {
    105.0 / (16.0 * PI) * (1.0 - R / 2.0).powi(3) * R.powi(2) / (R.powi(2) + 0.01)
}

fn forces(x: [Vector; 4], v: [Vector; 4]) -> [Vector; 4] {
    std::array::from_fn(|i| {
        let mut total = [0.0; 3];
        for j in 0..4 {
            if i == j {
                continue;
            }
            let dx = std::array::from_fn(|k| x[i][k] - x[j][k]);
            let dv = std::array::from_fn(|k| v[i][k] - v[j][k]);
            let grad = Kernel::Dim3.grad_w(dx, H);
            let pair = morris_viscous_force(1.0, 1.0, 1.0, 1.0, MU[i], MU[j], dx, dv, grad, H);
            for k in 0..3 {
                total[k] += pair[k];
            }
        }
        total
    })
}

fn assert_force(node: usize, actual: Vector, expected: Vector) {
    for k in 0..3 {
        assert!(
            (actual[k] - expected[k]).abs() <= 1e-13,
            "node {node}, component {k}: got {}, expected {}",
            actual[k],
            expected[k]
        );
    }
}

#[test]
fn transverse_chain_matches_series_resistance() {
    let x = std::array::from_fn(|i| [i as f64 * R, 0.0, 0.0]);
    let v = [1.0, 3.0 / 7.0, 1.0 / 7.0, 0.0].map(|speed| [0.0, speed, 0.0]);
    let f = forces(x, v);
    let terminal = 12.0 * edge_scale() / 7.0;
    assert_force(0, f[0], [0.0, -terminal, 0.0]);
    assert_force(1, f[1], [0.0; 3]);
    assert_force(2, f[2], [0.0; 3]);
    assert_force(3, f[3], [0.0, terminal, 0.0]);
}

#[test]
fn balanced_star_matches_eliminated_triangle() {
    let leaves = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let [a, b, c] = leaves.map(|axis| axis.map(|u| R * u));
    let center = [3.0 / 17.0, 5.0 / 17.0, 9.0 / 17.0];
    let f = forces(
        [[0.0; 3], a, b, c],
        [center, leaves[0], leaves[1], leaves[2]],
    );
    assert_force(0, f[0], [0.0; 3]);

    let g = [3.0, 5.0, 9.0];
    for i in 0..3 {
        let expected = std::array::from_fn(|k| {
            edge_scale()
                * (0..3)
                    .filter(|&j| j != i)
                    .map(|j| g[i] * g[j] * (leaves[j][k] - leaves[i][k]) / 17.0)
                    .sum::<f64>()
        });
        assert_force(i + 1, f[i + 1], expected);
    }
}
