use soil_sph_constitutive::morris_viscous_force;
use soil_sph_kernel::Kernel;
use std::f64::consts::PI;

type Vector = [f64; 3];
const H: f64 = 0.65;
const N: usize = 5;
const X: [Vector; N] = [
    [0.0, -0.95, 0.1],
    [0.18, -0.46, -0.2],
    [-0.22, 0.05, 0.03],
    [0.31, 0.37, 0.14],
    [-0.08, 0.89, -0.09],
];
const MASS: [f64; N] = [0.7, 1.3, 0.9, 1.6, 1.1];
const RHO: [f64; N] = [1.02, 0.96, 1.0, 1.05, 0.99];
const MU: [f64; N] = [0.12, 0.08, 0.19, 0.15, 0.07];

fn difference(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|k| a[k] - b[k])
}

fn forces(v: &[Vector; N]) -> [Vector; N] {
    std::array::from_fn(|i| {
        let mut net = [0.0; 3];
        for j in 0..N {
            if i == j {
                continue;
            }
            let dx = difference(X[i], X[j]);
            let force = morris_viscous_force(
                MASS[i],
                MASS[j],
                RHO[i],
                RHO[j],
                MU[i],
                MU[j],
                dx,
                difference(v[i], v[j]),
                Kernel::Dim3.grad_w(dx, H),
                H,
            );
            for k in 0..3 {
                net[k] += force[k];
            }
        }
        net
    })
}

fn pair_dissipation(v: &[Vector; N]) -> f64 {
    let mut loss = 0.0;
    for i in 0..N {
        for j in 0..i {
            let r2: f64 = (0..3).map(|k| (X[i][k] - X[j][k]).powi(2)).sum();
            let q = r2.sqrt() / H;
            if q >= 2.0 {
                continue;
            }
            // Analytic -r dW/dr for the 3D Wendland C2 kernel.
            let radial = 105.0 * q.powi(2) * (1.0 - q / 2.0).powi(3) / (16.0 * PI * H.powi(3));
            let speed2: f64 = (0..3).map(|k| (v[i][k] - v[j][k]).powi(2)).sum();
            let volumes = (MASS[i] / RHO[i]) * (MASS[j] / RHO[j]);
            loss += volumes * (MU[i] + MU[j]) * radial * speed2 / (r2 + (0.1 * H).powi(2));
        }
    }
    loss
}

fn power(f: &[Vector; N], v: &[Vector; N]) -> f64 {
    f.iter()
        .flatten()
        .zip(v.iter().flatten())
        .map(|(a, b)| a * b)
        .sum()
}

#[test]
fn channel_work_balances_pair_loss_in_both_frames() {
    let v = X.map(|[_, y, _]| [1.0 - y * y, 0.04 * y, -0.07 * y]);
    let boosted = v.map(|[u, v, w]| [u + 2.5, v - 1.25, w + 0.75]);
    let loss = pair_dissipation(&v);
    assert!(loss.is_finite() && loss > 0.0);
    let base = forces(&v);
    let shifted = forces(&boosted);
    for (f, velocities) in [(&base, &v), (&shifted, &boosted)] {
        let work_rate = power(f, velocities);
        assert!(
            (work_rate + loss).abs() <= 1e-13 * loss,
            "power={work_rate}, loss={loss}"
        );
        for k in 0..3 {
            let net: f64 = f.iter().map(|a| a[k]).sum();
            let scale: f64 = f.iter().map(|a| a[k].abs()).sum();
            assert!(net.abs() <= 1e-13 * scale, "momentum rate[{k}]={net}");
        }
    }
    for i in 0..N {
        for k in 0..3 {
            let (a, b) = (base[i][k], shifted[i][k]);
            assert!(
                (a - b).abs() <= 1e-13 * a.abs(),
                "force[{i}][{k}]: {a} vs {b}"
            );
        }
    }
}

#[test]
fn uniform_translation_has_no_viscous_force_or_work() {
    let v = [[1.75, -0.5, 0.25]; N];
    let f = forces(&v);
    assert_eq!(f, [[0.0; 3]; N]);
    assert_eq!(pair_dissipation(&v), 0.0);
    assert_eq!(power(&f, &v), 0.0);
}
