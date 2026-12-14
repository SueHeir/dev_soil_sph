use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::TAU;

const NORMAL: [f64; 3] = [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0];
const U: [f64; 3] = [2.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0];
const V: [f64; 3] = [-2.0 / 3.0, 2.0 / 3.0, -1.0 / 3.0];

// (a, exact cap mass M, normal moment N including the plane flux)
const CAPS: [(f64, f64, f64); 3] = [
    (0.5, 22599.0 / 131072.0, 54675.0 / 131072.0),
    (1.0, 13.0 / 512.0, 79.0 / 512.0),
    (1.5, 79.0 / 131072.0, 1411.0 / 131072.0),
];

fn gauss8(lo: f64, hi: f64) -> impl Iterator<Item = (f64, f64)> {
    let mid = (hi + lo) * 0.5;
    let half = (hi - lo) * 0.5;
    [
        (0.183_434_642_495_649_8, 0.362_683_783_378_362),
        (0.525_532_409_916_329, 0.313_706_645_877_887_3),
        (0.796_666_477_413_626_7, 0.222_381_034_453_374_5),
        (0.960_289_856_497_536_3, 0.101_228_536_290_376_3),
    ]
    .into_iter()
    .flat_map(move |(t, w)| [(mid - half * t, half * w), (mid + half * t, half * w)])
}

fn visit_cap(a: f64, h: f64, mut visit: impl FnMut(f64, [f64; 3], f64)) {
    let dphi = TAU / 8.0;
    for (r, dr) in gauss8(a * h, 2.0 * h) {
        for (mu, dmu) in gauss8(a * h / r, 1.0) {
            let transverse = (1.0 - mu * mu).sqrt();
            let dv = r * r * dr * dmu * dphi;
            for k in 0..8 {
                let (sin, cos) = (f64::from(k) * dphi).sin_cos();
                let x = std::array::from_fn(|i| {
                    r * (mu * NORMAL[i] + transverse * (cos * U[i] + sin * V[i]))
                });
                visit(r, x, dv);
            }
        }
    }
}

#[test]
fn wall_cap_mass() {
    for (a, expected, _) in CAPS {
        for h in [0.75, 2.0] {
            let mut mass = 0.0;
            visit_cap(a, h, |r, _, dv| mass += Kernel::Dim3.w(r, h) * dv);
            let error = (mass - expected).abs();
            assert!(
                error.is_finite() && error <= 1e-12,
                "a={a}, h={h}: mass={mass}, expected={expected}, error={error}"
            );
        }
    }
}

#[test]
fn wall_cap_negative_gradient_moment() {
    for (a, m, n) in CAPS {
        for h in [0.75, 2.0] {
            let mut moment = [[0.0; 3]; 3];
            visit_cap(a, h, |_, x, dv| {
                let grad = Kernel::Dim3.grad_w(x, h);
                for (row, g) in moment.iter_mut().zip(grad) {
                    for (entry, component) in row.iter_mut().zip(x) {
                        *entry -= g * component * dv;
                    }
                }
            });
            for (i, row) in moment.iter().enumerate() {
                for (j, &actual) in row.iter().enumerate() {
                    let diagonal = if i == j { m } else { 0.0 };
                    let expected = diagonal + (n - m) * NORMAL[i] * NORMAL[j];
                    let error = (actual - expected).abs();
                    assert!(error.is_finite() && error <= 1e-12,
                        "a={a}, h={h}: moment[{i}][{j}]={actual}, expected={expected}, error={error}");
                }
            }
        }
    }
}
