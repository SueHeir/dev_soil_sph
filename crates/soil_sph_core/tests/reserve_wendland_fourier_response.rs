use soil_sph_core::soil_sph_kernel::Kernel::Dim3;
use std::f64::consts::PI;

const LENGTHS: [f64; 2] = [0.37, 1.6];

fn exact_response(m: i32) -> f64 {
    let a = f64::from(m) * PI;
    let c = if m % 2 == 0 { 1.0 } else { -1.0 };
    42.0 * ((480.0 - 120.0 * c) / a.powi(6) - (2880.0 - 2880.0 * c) / a.powi(8))
}

fn radial_integral(h: f64, f: impl Fn(f64) -> f64) -> f64 {
    const PANELS: i32 = 128;
    let half_width = h / f64::from(PANELS);
    let offset = (3.0_f64 / 5.0).sqrt() * half_width;
    let shell = |r: f64| 4.0 * PI * r * r * f(r);
    let mut sum = 0.0;
    for i in 0..PANELS {
        let mid = f64::from(2 * i + 1) * half_width;
        sum += 5.0 * (shell(mid - offset) + shell(mid + offset)) + 8.0 * shell(mid);
    }
    sum * half_width / 9.0
}

fn check_response(actual: f64, expected: f64, h: f64, m: i32) {
    assert!(
        actual.is_finite()
            && expected.is_finite()
            && (actual - expected).abs() <= 1e-9 * expected.abs(),
        "h={h}, m={m}: measured {actual:e}, expected {expected:e}"
    );
}

#[test]
fn kernel_response_is_positive_and_matches_closed_form() {
    for h in LENGTHS {
        for m in 1..=5 {
            let k = f64::from(m) * PI / (2.0 * h);
            let response = radial_integral(h, |r| {
                let x = k * r;
                Dim3.w(r, h) * x.sin() / x
            });
            check_response(response, exact_response(m), h, m);
            assert!(response > 0.0, "h={h}, m={m}: response={response:e}");
        }
    }
}

#[test]
fn radial_derivative_response_matches_negative_k_times_closed_form() {
    for h in LENGTHS {
        for m in 1..=5 {
            let k = f64::from(m) * PI / (2.0 * h);
            let response = radial_integral(h, |r| {
                let x = k * r;
                let j1 = x.sin() / (x * x) - x.cos() / x;
                Dim3.dw_dr(r, h) * j1
            });
            check_response(response, -k * exact_response(m), h, m);
        }
    }
}
