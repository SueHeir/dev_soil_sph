use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

// Each side times its bond has degree 6. Integrating two linear-bound
// intervals leaves degree at most 20 in a; the 12-point rule is exact to 23.
fn gauss_12(lo: f64, hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    const PAIRS: [(f64, f64); 6] = [
        (0.1252334085114689, 0.24914704581340277),
        (0.3678314989981802, 0.2334925365383548),
        (0.5873179542866175, 0.20316742672306592),
        (0.7699026741943047, 0.16007832854334622),
        (0.9041172563704749, 0.10693932599531843),
        (0.9815606342467192, 0.04717533638651183),
    ];
    let mid = (lo + hi) * 0.5;
    let half = (hi - lo) * 0.5;
    let mut sum = 0.0;
    for (node, weight) in PAIRS {
        let offset = half * node;
        sum += weight * (f(mid - offset) + f(mid + offset));
    }
    half * sum
}

fn assert_relative(actual: f64, expected: f64) {
    let error = (actual - expected).abs() / expected.abs();
    assert!(
        error <= 1e-11,
        "actual={actual}, expected={expected}, relative error={error:e}"
    );
}

#[test]
fn mayer_triangle_third_virial_coefficient() {
    let h: f64 = 0.75;
    let radius = 2.0 * h;
    let amplitude = 21.0 / (16.0 * PI * h.powi(3));
    // The minus sign in B3 cancels the sign of three Mayer bonds -W/A.
    let side = |r| r * Kernel::Dim3.w(r, h) / amplitude;
    let ordered = gauss_12(0.0, radius, |a| {
        side(a) * gauss_12(a / 2.0, a, |b| side(b) * gauss_12(a - b, b, side))
    });
    let b3 = (8.0 * PI.powi(2) / 3.0) * 6.0 * ordered;

    // In units of R, p(x) = x(1-x)^4(1+4x) integrates to 1/14.
    // From the unit cube subtract three disjoint nontriangles like x > y+z.
    // Each monomial x^i y^j z^k there integrates to
    // j! k! / ((j+k+2)! (i+j+k+3)), giving 2497795/54752810112
    // for p(x)p(y)p(z). Multiply the remainder by 8π²R⁶/3.
    let expected = PI.powi(2) * radius.powi(6) * 4_153_421.0 / 6_844_101_264.0;
    assert_relative(b3, expected);
}

#[test]
fn soft_bond_dilation_with_two_hard_exclusions() {
    let h: f64 = 1.25;
    let radius = 2.0 * h;
    let amplitude = 21.0 / (16.0 * PI * h.powi(3));
    let response = gauss_12(0.0, radius, |r| {
        let dilation = -r * Kernel::Dim3.dw_dr(r, h) / amplitude;
        // The two exclusion spheres intersect in two caps of height t = R-r/2,
        // each of volume πt²(R-t/3).
        let lens = PI * (4.0 * radius + r) * (2.0 * radius - r).powi(2) / 12.0;
        4.0 * PI * r.powi(2) * dilation * lens
    });

    // For x = r/R, dilation is 20x²(1-x)³. Dividing by π²R⁶ leaves
    // (20/3) ∫₀¹ x⁴(1-x)³(16-12x+x³) dx = 5/22.
    let expected = 5.0 * PI.powi(2) * radius.powi(6) / 22.0;
    assert_relative(response, expected);
}
