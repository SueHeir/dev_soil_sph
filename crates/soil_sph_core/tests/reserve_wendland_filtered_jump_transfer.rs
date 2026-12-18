use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

const LEFT: f64 = 3.0;
const RIGHT: f64 = -1.0;

fn gauss16(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    const PAIRS: [(f64, f64); 8] = [
        (0.09501250983763744, 0.1894506104550685),
        (0.2816035507792589, 0.1826034150449236),
        (0.45801677765722737, 0.16915651939500254),
        (0.6178762444026438, 0.14959598881657674),
        (0.755404408355003, 0.12462897125553388),
        (0.8656312023878318, 0.09515851168249278),
        (0.9445750230732326, 0.06225352393864789),
        (0.9894009349916499, 0.027152459411754096),
    ];
    let mid = (a + b) / 2.0;
    let half = (b - a) / 2.0;
    half * PAIRS
        .into_iter()
        .map(|(x, w)| w * (f(mid - half * x) + f(mid + half * x)))
        .sum::<f64>()
}

fn across_jump(h: f64, f: impl Fn(f64) -> f64) -> f64 {
    gauss16(-2.0 * h, 0.0, &f) + gauss16(0.0, 2.0 * h, f)
}

fn stress(z: f64, h: f64, left: f64, right: f64) -> f64 {
    let d = z.abs();
    let cap = 2.0 * PI * gauss16(d, 2.0 * h, |r| r * (r - d) * Kernel::Dim3.w(r, h));
    let c = if z < 0.0 { 1.0 - cap } else { cap };
    let u = c * left + (1.0 - c) * right;
    let q = c * left.powi(2) + (1.0 - c) * right.powi(2);
    q - u * u
}

fn check(h: f64, actual: f64, expected: f64) {
    assert!(
        actual.is_finite() && (actual - expected).abs() <= 1e-10,
        "h={h}: got {actual}, expected {expected}"
    );
}

#[test]
fn integrated_stress_matches_wendland_cap_moment() {
    // For x = 1 - |z|/(2h), the smaller cap is
    // P(x) = 21 ∫₀ˣ (x-t)t⁴(1-t)(5-4t) dt = (7x⁶-9x⁷+3x⁸)/2.
    // Reflection gives 4 ∫₀¹ P(1-P) dx = 2(7/7-9/8+3/9)
    // - (49/13-126/14+123/15-54/16+9/17) = 7771/26520.
    for h in [0.5, 1.5] {
        let integral = across_jump(h, |z| stress(z, h, LEFT, RIGHT));
        check(h, integral, (LEFT - RIGHT).powi(2) * h * 7771.0 / 26520.0);
    }
}

#[test]
fn burgers_transfer_reverses_with_the_jump() {
    // C runs from 1 to 0, so the cubic coefficient is ∫₀¹ C(1-C) dC / 2.
    for h in [0.5, 1.5] {
        for (left, right) in [(LEFT, RIGHT), (RIGHT, LEFT)] {
            let jump = left - right;
            let transfer = across_jump(h, |z| {
                let du = jump
                    * PI
                    * gauss16(z.abs(), 2.0 * h, |r| {
                        (r * r - z * z) * Kernel::Dim3.dw_dr(r, h)
                    });
                -stress(z, h, left, right) * du / 2.0
            });
            check(h, transfer, jump.powi(3) / 12.0);
        }
    }
}
