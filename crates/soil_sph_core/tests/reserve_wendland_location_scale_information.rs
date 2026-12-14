use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

fn radial_integral(integrand: impl Fn(f64, f64, f64) -> f64) -> f64 {
    const PANELS: usize = 128;
    let half_width = 1.0 / PANELS as f64;
    let x = (3.0_f64 / 5.0).sqrt();
    let nodes = [(-x, 5.0 / 9.0), (0.0, 8.0 / 9.0), (x, 5.0 / 9.0)];
    let kernel = Kernel::Dim3;
    let mut sum = 0.0;
    for panel in 0..PANELS {
        let center = (2 * panel + 1) as f64 * half_width;
        for (node, weight) in nodes {
            let r = center + half_width * node;
            sum += weight * r * r * integrand(r, kernel.w(r, 1.0), kernel.dw_dr(r, 1.0));
        }
    }
    4.0 * PI * half_width * sum
}

#[test]
fn location_fisher_information_trace() {
    let trace = radial_integral(|_, w, d| d * d / w);
    let expected = 805.0 / 512.0 + 13125.0 * 5.0_f64.ln() / 2048.0;
    assert!(
        (trace - expected).abs() <= 1e-10,
        "trace={trace}, expected={expected}"
    );
}

#[test]
fn log_bandwidth_fisher_information() {
    let mean_score = radial_integral(|r, w, d| -(3.0 * w + r * d));
    assert!(mean_score.abs() <= 1e-10, "mean scale score={mean_score}");

    let information = radial_integral(|r, w, d| (3.0 * w + r * d).powi(2) / w);
    let expected = 31525.0 / 2048.0 + 13125.0 * 5.0_f64.ln() / 8192.0 - 9.0;
    assert!(
        (information - expected).abs() <= 1e-10,
        "information={information}, expected={expected}"
    );
}
