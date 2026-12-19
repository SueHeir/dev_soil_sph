use soil_sph_core::prelude::{morris_viscous_force, Kernel};
use std::f64::consts::PI;

const R: i32 = 13;
const SIDE: usize = (2 * R + 1) as usize;
type Grid = [[f64; SIDE]; SIDE];

fn index(x: i32) -> usize {
    (x + R) as usize
}

fn impulse() -> Grid {
    let mut v = [[0.0; SIDE]; SIDE];
    v[index(0)][index(0)] = 1.0;
    v
}

fn step(v: &Grid) -> Grid {
    let c = 105.0 / (16.0 * PI) * 0.25_f64.powi(3) * 2.25 / 2.26;
    let mut next = [[0.0; SIDE]; SIDE];
    for x in -R..=R {
        for y in -R..=R {
            let center = v[index(x)][index(y)];
            let mut fz = 0.0;
            for i in -1..=1 {
                for j in -1..=1 {
                    if i == 0 && j == 0 {
                        continue;
                    }
                    let neighbor = if (x + i).abs() <= R && (y + j).abs() <= R {
                        v[index(x + i)][index(y + j)]
                    } else {
                        0.0
                    };
                    let dx = [-1.5 * f64::from(i), -1.5 * f64::from(j), 0.0];
                    let dv = [0.0, 0.0, center - neighbor];
                    let grad = Kernel::Dim3.grad_w(dx, 1.0);
                    fz += morris_viscous_force(1.0, 1.0, 1.0, 1.0, 0.5, 0.5, dx, dv, grad, 1.0)[2];
                }
            }
            let value = center + fz / (4.0 * c);
            assert!(value.is_finite(), "nonfinite velocity at ({x},{y})");
            next[index(x)][index(y)] = value;
        }
    }
    next
}

fn binom(n: i32, k: i32) -> f64 {
    if !(0..=n).contains(&k) {
        return 0.0;
    }
    f64::from((1..=k).fold(1, |b, i| b * (n - i + 1) / i))
}

fn walk_count(n: i32, displacement: i32) -> f64 {
    let twice_k = n + displacement;
    if twice_k % 2 == 0 {
        binom(n, twice_k / 2)
    } else {
        0.0
    }
}

#[test]
fn diagonal_walk_distribution() {
    let mut v = impulse();
    for n in 1..=12 {
        v = step(&v);
        if matches!(n, 6 | 11 | 12) {
            for x in -R..=R {
                for y in -R..=R {
                    let expected = walk_count(n, x + y) * walk_count(n, x - y) / 4.0_f64.powi(n);
                    let actual = v[index(x)][index(y)];
                    assert!(
                        (actual - expected).abs() <= 2e-13,
                        "step {n}, ({x},{y}): {actual} vs {expected}"
                    );
                }
            }
        }
    }
}

#[test]
fn diagonal_first_passage_and_survival() {
    let mut v = impulse();
    let mut cumulative = 0.0;
    for n in 1..=12 {
        v = step(&v);
        let mut flux = 0.0;
        for x in (3 - R)..=R {
            let site = &mut v[index(x)][index(3 - x)];
            flux += *site;
            *site = 0.0;
        }
        let expected = if n >= 3 && n % 2 == 1 {
            3.0 * binom(n, (n + 3) / 2) / (f64::from(n) * 2.0_f64.powi(n))
        } else {
            0.0
        };
        cumulative += expected;
        let inventory: f64 = v.iter().flatten().sum();
        let surviving = 1.0 - cumulative;
        assert!(
            flux.is_finite() && (flux - expected).abs() <= 2e-13,
            "step {n}: flux {flux} vs {expected}"
        );
        assert!(
            inventory.is_finite() && (inventory - surviving).abs() <= 2e-13,
            "step {n}: inventory {inventory} vs {surviving}"
        );
    }
}
