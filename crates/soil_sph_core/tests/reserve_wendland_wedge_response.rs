use soil_sph_core::soil_sph_kernel::Kernel::Dim2;
use std::f64::consts::PI;

fn gl16() -> impl Iterator<Item = (f64, f64)> {
    [
        (0.09501250983763744, 0.1894506104550685),
        (0.2816035507792589, 0.1826034150449236),
        (0.45801677765722737, 0.16915651939500254),
        (0.6178762444026438, 0.14959598881657674),
        (0.755404408355003, 0.12462897125553388),
        (0.8656312023878318, 0.09515851168249278),
        (0.9445750230732326, 0.06225352393864789),
        (0.9894009349916499, 0.027152459411754096),
    ]
    .into_iter()
    .flat_map(|(x, w)| [(-x, w), (x, w)])
}

fn wedge(h: f64, a: f64, mut sample: impl FnMut([f64; 2], f64, f64)) {
    for (u, wr) in gl16() {
        let r = h * (1.0 + u);
        for (v, wt) in gl16() {
            let (sin, cos) = (a * v).sin_cos();
            sample([r * cos, r * sin], r, r * h * a * wr * wt);
        }
    }
}

fn check<const N: usize>(h: f64, a: f64, actual: [f64; N], expected: [f64; N]) {
    for (i, (value, target)) in actual.into_iter().zip(expected).enumerate() {
        let error = (value - target).abs();
        assert!(
            error.is_finite() && error < 1e-11,
            "h={h}, a={a}, component {i}: got {value}, expected {target}, error={error:e}"
        );
    }
}

#[test]
fn normalized_vector_jacobian_at_wedge_tip() {
    for h in [0.75, 2.0] {
        for a in [PI / 4.0, 2.0 * PI / 3.0] {
            let mut mass = 0.0;
            let mut first = [0.0; 2];
            let mut d_mass = [0.0; 2];
            let mut d_first = [[0.0; 2]; 2];
            wedge(h, a, |x, r, area| {
                let weight = Dim2.w(r, h) * area;
                let grad = Dim2.grad_w([-x[0], -x[1], 0.0], h);
                mass += weight;
                for i in 0..2 {
                    first[i] += x[i] * weight;
                    d_mass[i] += grad[i] * area;
                    for j in 0..2 {
                        d_first[i][j] += x[i] * grad[j] * area;
                    }
                }
            });
            let jac =
                |i: usize, j: usize| (mass * d_first[i][j] - first[i] * d_mass[j]) / (mass * mass);

            // Radial integration by parts gives 2 E[e eᵀ] for d_first/mass
            // and E[h/r] E[e]/h for d_mass/mass, with e = x/r.
            let s = a.sin() / a;
            let c = 0.5 + (2.0 * a).sin() / (4.0 * a);
            let bias = (2.0 / 3.0) * (7.0 / 3.0) * s * s;
            check(
                h,
                a,
                [jac(0, 0), jac(0, 1), jac(1, 0), jac(1, 1)],
                [2.0 * c - bias, 0.0, 0.0, 2.0 * (1.0 - c)],
            );
        }
    }
}

fn solve_normal_equations(mut rows: [[f64; 4]; 3]) -> [f64; 3] {
    for k in 0..3 {
        let pivot = rows[k][k];
        assert!(pivot.is_finite() && pivot > 0.0);
        for entry in &mut rows[k] {
            *entry /= pivot;
        }
        let normalized = rows[k];
        for (i, row) in rows.iter_mut().enumerate() {
            if i != k {
                let factor = row[k];
                for (entry, coefficient) in row.iter_mut().zip(normalized) {
                    *entry -= factor * coefficient;
                }
            }
        }
    }
    rows.map(|row| row[3])
}

#[test]
fn weighted_affine_fit_of_squared_radius_on_wedge() {
    for h in [0.75, 2.0] {
        for a in [PI / 4.0, 2.0 * PI / 3.0] {
            let mut rows = [[0.0; 4]; 3];
            wedge(h, a, |[x1, x2], r, area| {
                let weight = Dim2.w(r, h) * area;
                let basis = [1.0, x1 / h, x2 / h];
                let target = (r / h).powi(2);
                for i in 0..3 {
                    for j in 0..3 {
                        rows[i][j] += weight * basis[i] * basis[j];
                    }
                    rows[i][3] += weight * basis[i] * target;
                }
            });

            // Reflection decouples the transverse term. The axial block has
            // rows [1, m1 S], [m1 S, m2 C] and right-hand side [m2, m3 S].
            let (m1, m2, m3) = (2.0 / 3.0, 5.0 / 9.0, 8.0 / 15.0);
            let s = a.sin() / a;
            let c = 0.5 + (2.0 * a).sin() / (4.0 * a);
            let det = m2 * c - m1 * m1 * s * s;
            let intercept = (m2 * m2 * c - m1 * m3 * s * s) / det;
            let axial = s * (m3 - m1 * m2) / det;
            check(h, a, solve_normal_equations(rows), [intercept, axial, 0.0]);
        }
    }
}
