use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::TAU;

// Positive nodes and weights of the symmetric 12-point Gauss-Legendre rule.
const GL12: [(f64, f64); 6] = [
    (0.125_233_408_511_468_9, 0.249_147_045_813_402_8),
    (0.367_831_498_998_180_2, 0.233_492_536_538_354_8),
    (0.587_317_954_286_617_5, 0.203_167_426_723_065_9),
    (0.769_902_674_194_304_7, 0.160_078_328_543_346_2),
    (0.904_117_256_370_474_9, 0.106_939_325_995_318_4),
    (0.981_560_634_246_719_2, 0.047_175_336_386_511_83),
];

fn disk(h: f64, mut sample: impl FnMut([f64; 3], f64, f64)) {
    let dtheta = TAU / 16.0;
    for (node, weight) in GL12 {
        for t in [-node, node] {
            let r = h * (1.0 + t);
            let area = h * weight * r * dtheta;
            for k in 0..16 {
                let (sin, cos) = (f64::from(k) * dtheta).sin_cos();
                sample([r * cos, r * sin, 0.0], r, area);
            }
        }
    }
}

fn velocity(x: f64, y: f64) -> [f64; 2] {
    [x * x, -2.0 * x * y]
}

#[test]
fn stress_at_origin_matches_angular_moments() {
    for h in [0.5, 1.0] {
        let mut mean = [0.0; 2];
        let mut second = [[0.0; 2]; 2];
        disk(h, |[sx, sy, _], r, area| {
            let u = velocity(-sx, -sy);
            let w = area * Kernel::Dim2.w(r, h);
            for i in 0..2 {
                mean[i] += w * u[i];
                for j in 0..2 {
                    second[i][j] += w * u[i] * u[j];
                }
            }
        });

        // Angular averages of cos², cos⁴ and cos² sin² are 1/2, 3/8 and 1/8.
        let a = 5.0 * h.powi(2) / 18.0;
        let b = 7.0 * h.powi(4) / 99.0;
        let expected = [[3.0 * b - a * a, 0.0], [0.0, 4.0 * b]];
        for i in 0..2 {
            for j in 0..2 {
                let tau = second[i][j] - mean[i] * mean[j];
                let error = (tau - expected[i][j]).abs();
                assert!(
                    error.is_finite() && error <= 1e-11,
                    "h={h}, tau[{i}][{j}]={tau}, absolute error={error}"
                );
            }
        }
    }
}

#[test]
fn stress_divergence_matches_hessian_contraction() {
    for h in [0.5, 1.0] {
        for p in [[1.0, -0.75], [-0.5, 1.25]] {
            let mut mean = [0.0; 2];
            let mut grad_mean = [[0.0; 2]; 2];
            let mut div_second = [0.0; 2];
            disk(h, |s, r, area| {
                let u = velocity(p[0] - s[0], p[1] - s[1]);
                let w = area * Kernel::Dim2.w(r, h);
                let grad = Kernel::Dim2.grad_w(s, h);
                for i in 0..2 {
                    mean[i] += w * u[i];
                    for j in 0..2 {
                        grad_mean[i][j] += area * grad[j] * u[i];
                        div_second[i] += area * grad[j] * u[i] * u[j];
                    }
                }
            });

            // For div u = 0, sum over j,k of (∂j∂k u_i)(∂k u_j) gives 4 p_i.
            let a = 5.0 * h.powi(2) / 18.0;
            for i in 0..2 {
                let mut div_tau = div_second[i];
                for j in 0..2 {
                    div_tau -= grad_mean[i][j] * mean[j] + mean[i] * grad_mean[j][j];
                }
                let error = (div_tau - 4.0 * a * p[i]).abs();
                assert!(
                    error.is_finite() && error <= 1e-11,
                    "h={h}, p={p:?}, div_tau[{i}]={div_tau}, absolute error={error}"
                );
            }
        }
    }
}
