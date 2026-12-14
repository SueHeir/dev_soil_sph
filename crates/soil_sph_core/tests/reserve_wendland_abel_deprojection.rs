use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

const ABS_TOL: f64 = 1e-10;

fn simpson(end: f64, panels: usize, f: impl Fn(f64) -> f64) -> f64 {
    let step = end / panels as f64;
    let mut sum = f(0.0) + f(end);
    for i in 1..panels {
        sum += 2.0 * f(i as f64 * step);
    }
    for i in 0..panels {
        sum += 4.0 * f((i as f64 + 0.5) * step);
    }
    sum * step / 6.0
}

fn exact_column(b: f64) -> f64 {
    if b == 0.0 {
        return 7.0 / (4.0 * PI);
    }

    let length = (4.0 - b * b).sqrt();
    let mut j = [0.0; 6];
    j[0] = length;
    j[1] = (2.0 * length + b * b * (length / b).asinh()) / 2.0;
    for n in 2..=5 {
        j[n] = (length * 2.0_f64.powi(n as i32) + n as f64 * b * b * j[n - 2]) / (n + 1) as f64;
    }
    let chord = j[0] - 2.5 * j[2] + 2.5 * j[3] - 15.0 / 16.0 * j[4] + j[5] / 8.0;
    2.0 * (21.0 / (16.0 * PI)) * chord
}

#[test]
fn column_matches_exact_chord_primitives() {
    for b in [0.0_f64, 0.5, 1.0, 1.5] {
        let expected = exact_column(b);
        let length = (4.0 - b * b).sqrt();
        for panels in [256, 512] {
            let column = 2.0 * simpson(length, panels, |z| Kernel::Dim3.w(b.hypot(z), 1.0));
            assert!(
                (column - expected).abs() <= ABS_TOL,
                "b={b}, panels={panels}: column={column}, expected={expected}"
            );
        }
    }
}

#[test]
fn inverse_abel_of_projected_gradient_recovers_normalized_kernel() {
    for r in [0.5_f64, 1.0, 1.5] {
        let expected = 21.0 / (16.0 * PI) * (1.0 - r / 2.0).powi(4) * (1.0 + 2.0 * r);
        let limit = (4.0 - r * r).sqrt();
        for panels in [256, 512] {
            let sigma_prime_over_b = |t: f64| {
                let b = r.hypot(t);
                let length = (4.0 - b * b).max(0.0).sqrt();
                2.0 * simpson(length, panels, |z| {
                    let radius = b.hypot(z);
                    Kernel::Dim3.dw_dr(radius, 1.0) / radius
                })
            };
            let recovered = -simpson(limit, panels, sigma_prime_over_b) / PI;
            assert!(
                (recovered - expected).abs() <= ABS_TOL,
                "r={r}, panels={panels}: recovered={recovered}, expected={expected}"
            );
        }
    }
}
