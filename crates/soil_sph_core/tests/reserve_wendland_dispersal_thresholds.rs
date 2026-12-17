use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

const H: f64 = 0.5;
const REPRODUCTION: f64 = 2.0;

fn check(actual: f64, expected: f64) {
    assert!(
        actual.is_finite() && (actual - expected).abs() <= 1e-9,
        "expected {expected}, got {actual}"
    );
}

fn gauss4(a: f64, b: f64) -> impl Iterator<Item = (f64, f64)> {
    let mid = (a + b) * 0.5;
    let half = (b - a) * 0.5;
    [
        (-0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
        (-0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
        (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
        (0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
    ]
    .into_iter()
    .map(move |(node, weight)| (mid + half * node, half * weight))
}

fn stationarity_and_speed(s: f64) -> (f64, f64) {
    let mut m = 0.0;
    let mut cosh_moment = 0.0;
    for panel in 0..32 {
        for (r, weight) in gauss4(panel as f64 / 32.0, (panel + 1) as f64 / 32.0) {
            let mass = weight * 4.0 * PI * r * r * Kernel::Dim3.w(r, H);
            let sr = s * r;
            m += mass * sr.sinh() / sr;
            cosh_moment += mass * sr.cosh();
        }
    }
    let d = cosh_moment - m;
    let growth = (REPRODUCTION * m).ln();
    let residual = d / m - growth;
    assert!(residual.is_finite() && growth.is_finite());
    (residual, growth / s)
}

#[test]
fn infinite_habitat_minimizing_exponent_and_spreading_speed() {
    let (mut lo, mut hi) = (1.0, 10.0);
    assert!(stationarity_and_speed(lo).0 < 0.0);
    assert!(stationarity_and_speed(hi).0 > 0.0);
    for _ in 0..55 {
        let mid = (lo + hi) * 0.5;
        if stationarity_and_speed(mid).0 < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let s = (lo + hi) * 0.5;
    let (residual, speed) = stationarity_and_speed(s);
    check(residual, 0.0);
    check(s, 4.791_790_313_731_945);
    check(speed, 0.299_148_769_008_254_7);
}

fn axial_density(x: f64) -> f64 {
    -PI * gauss4(x.abs(), 1.0)
        .map(|(r, weight)| weight * (r * r - x * x) * Kernel::Dim3.dw_dr(r, H))
        .sum::<f64>()
}

fn slab_mode(width: f64) -> (f64, f64) {
    const N: usize = 256;
    let dx = width / N as f64;
    let density: Vec<_> = (0..=N).map(|i| axial_density(i as f64 * dx)).collect();
    let weights: Vec<_> = (0..=N)
        .map(|j| {
            let coefficient = match j {
                0 | N => 1.0,
                _ if j % 2 == 0 => 2.0,
                _ => 4.0,
            };
            coefficient * dx / 3.0
        })
        .collect();

    let mut mode = [1.0; N + 1];
    let mut eigenvalue = 0.0;
    for _ in 0..32 {
        let mut next = [0.0; N + 1];
        for (i, value) in next.iter_mut().enumerate() {
            *value = (0..=N)
                .map(|j| density[i.abs_diff(j)] * weights[j] * mode[j])
                .sum();
        }
        eigenvalue = next[N / 2];
        assert!(eigenvalue.is_finite() && eigenvalue > 0.0);
        mode = next.map(|value| value / eigenvalue);
        assert!(mode.iter().all(|value| value.is_finite()));
    }
    (eigenvalue, mode[0])
}

#[test]
fn hostile_exterior_slab_growth_crosses_unity() {
    let (narrow, narrow_edge) = slab_mode(0.25);
    check(narrow, 0.350_510_383_224_72);
    check(narrow_edge, 0.905_054_085_148_05);
    assert!(REPRODUCTION * narrow < 1.0);

    let (wide, wide_edge) = slab_mode(0.6);
    check(wide, 0.664_001_159_375_71);
    check(wide_edge, 0.646_866_118_907_20);
    assert!(REPRODUCTION * wide > 1.0);
}
