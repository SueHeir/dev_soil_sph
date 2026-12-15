use soil_sph_core::prelude::{morris_viscous_force, Kernel};
use std::f64::consts::PI;

const CENTER: usize = 24;
const SITES: usize = 2 * CENTER + 1;
const C: f64 = 105.0 / (16.0 * PI) * 0.25 * 0.25 * 0.25 * 2.25 / 2.26;
type Field = [[f64; 2]; SITES];

fn apply(v: &Field, defect_mass: f64) -> Field {
    let mass = |i| if i == CENTER { defect_mass } else { 1.0 };
    std::array::from_fn(|i| {
        let mi = mass(i);
        let mut force = [0.0; 2];
        for (j, vj) in v.iter().enumerate() {
            if i == j {
                continue;
            }
            let mj = mass(j);
            let dx = [1.5 * (i as f64 - j as f64), 0.0, 0.0];
            let dv = [0.0, v[i][0] - vj[0], v[i][1] - vj[1]];
            let grad = Kernel::Dim3.grad_w(dx, 1.0);
            let [_, fy, fz] = morris_viscous_force(mi, mj, mi, mj, 0.5, 0.5, dx, dv, grad, 1.0);
            force[0] += fy;
            force[1] += fz;
        }
        force.map(|f| {
            let value = -f / (mi * C);
            assert!(value.is_finite(), "nonfinite output at site index {i}");
            value
        })
    })
}

fn check(n: i32, actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 2e-12,
        "n={n}: got {actual}, expected {expected}"
    );
}

#[test]
fn light_defect_localizes_a_mode_above_the_uniform_band() {
    let mut v = [[0.0; 2]; SITES];
    v[CENTER][0] = 1.0;
    for iteration in 1..=160 {
        let next = apply(&v, 0.5);
        let multiplier = next[CENTER][0];
        if iteration == 160 {
            check(0, multiplier, 16.0 / 3.0);
        }
        v = next.map(|pair| pair.map(|x| x / multiplier));
    }
    for n in -8_i32..=8 {
        check(
            n,
            v[(CENTER as i32 + n) as usize][0],
            (-1.0_f64 / 3.0).powi(n.abs()),
        );
    }
}

#[test]
fn heavy_defect_matches_the_extended_eigenmode_phase() {
    let k = PI / 3.0;
    let lambda = 2.0 - 2.0 * k.cos();
    let [tr, ti] = [0.75, 3.0_f64.sqrt() / 4.0];
    let [rr, ri] = [tr - 1.0, ti];
    let v: Field = std::array::from_fn(|i| {
        let n = i as i32 - CENTER as i32;
        let (s, c) = (k * f64::from(n)).sin_cos();
        if n <= 0 {
            [c + rr * c + ri * s, s + ri * c - rr * s]
        } else {
            [tr * c - ti * s, tr * s + ti * c]
        }
    });
    let lv = apply(&v, 2.0);
    for i in 1..SITES - 1 {
        let n = i as i32 - CENTER as i32;
        check(n, lv[i][0], lambda * v[i][0]);
        check(n, lv[i][1], lambda * v[i][1]);
    }
}
