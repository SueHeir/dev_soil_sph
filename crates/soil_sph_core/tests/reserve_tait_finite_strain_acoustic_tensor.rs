use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_dp_drho, tait_pressure, NewtonianFluidParams,
};
use std::array::from_fn;

type Vector = [f64; 3];
type Matrix = [Vector; 3];

fn params() -> NewtonianFluidParams {
    NewtonianFluidParams {
        rho_0: 1.0,
        gamma: 2.0,
        p_background: 0.0,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(2.0_f64.sqrt())
    }
}

fn dot(a: Vector, b: Vector) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: Vector, b: Vector) -> Vector {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn piola(f: Matrix, params: &NewtonianFluidParams) -> Matrix {
    let cof = [cross(f[1], f[2]), cross(f[2], f[0]), cross(f[0], f[1])];
    let det = dot(f[0], cof[0]);
    let scale = (1.0 + det * tait_pressure(1.0 / det, params)) / det;
    from_fn(|i| from_fn(|j| f[i][j] - scale * cof[i][j]))
}

fn check(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "got {actual}, expected {expected} within {tolerance}"
    );
}

#[test]
fn traction_free_uniaxial_stretch() {
    let params = params();
    let stress = |b| piola([[2.0, 0.0, 0.0], [0.0, b, 0.0], [0.0, 0.0, b]], &params);
    let (mut lo, mut hi) = (0.5, 1.0);
    assert!(stress(lo)[1][1] < 0.0 && stress(hi)[1][1] > 0.0);
    for _ in 0..64 {
        let mid = (lo + hi) / 2.0;
        if stress(mid)[1][1] < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let b = (lo + hi) / 2.0;
    let expected_b2 = (1.0 + 7.0_f64.sqrt()) / 6.0;
    let p = stress(b);
    check(p[1][1], 0.0, 2e-12);
    check(b * b, expected_b2, 2e-12);
    check(p[0][0], 2.0 - expected_b2 / 2.0, 2e-12);
}

#[test]
fn acoustic_tensor_entries_and_modes_under_shear() {
    let params = params();
    let f = [[1.2, 0.3, 0.0], [0.0, 0.9, -0.2], [0.0, 0.0, 1.1]];
    let n = [2.0 / 3.0, -1.0 / 3.0, 2.0 / 3.0];
    let h = 1e-5;
    let mut q = [[0.0; 3]; 3];
    for col in 0..3 {
        let traction = |s: f64| {
            let mut shifted = f;
            shifted[col] = from_fn(|j| f[col][j] + s * n[j]);
            piola(shifted, &params).map(|row| dot(row, n))
        };
        let plus = traction(h);
        let minus = traction(-h);
        for i in 0..3 {
            q[i][col] = (plus[i] - minus[i]) / (2.0 * h);
        }
    }

    // Solve F^T a = n by forward substitution, independently of the cofactors.
    let x = n[0] / f[0][0];
    let y = (n[1] - f[0][1] * x) / f[1][1];
    let z = (n[2] - f[1][2] * y) / f[2][2];
    let a = [x, y, z];
    let det = f[0][0] * f[1][1] * f[2][2];
    let k = 1.0 + tait_dp_drho(1.0 / det, &params);
    for i in 0..3 {
        for j in 0..3 {
            let identity = if i == j { 1.0 } else { 0.0 };
            check(q[i][j], identity + k * a[i] * a[j], 3e-9);
        }
    }

    let transverse = [-y, x, 0.0];
    for (v, lambda) in [
        (transverse, 1.0),
        (cross(a, transverse), 1.0),
        (a, 1.0 + k * dot(a, a)),
    ] {
        let norm = dot(v, v).sqrt();
        let unit = v.map(|component| component / norm);
        for i in 0..3 {
            check(dot(q[i], unit), lambda * unit[i], 3e-9);
        }
    }
}
