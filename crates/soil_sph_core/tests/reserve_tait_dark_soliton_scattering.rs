//! Manufactured dispersive identities for the Tait law, not an SPH solver test.

use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_dp_drho, tait_pressure, NewtonianFluidParams,
};
use std::f64::consts::SQRT_2;

fn fluid(gamma: f64) -> NewtonianFluidParams {
    NewtonianFluidParams {
        gamma,
        rho_0: 1.0,
        p_background: 0.0,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(1.0)
    }
}

fn rk4<const N: usize>(
    x: f64,
    y: [f64; N],
    h: f64,
    rhs: impl Fn(f64, [f64; N]) -> [f64; N],
) -> [f64; N] {
    let shift = |k: [f64; N], dx: f64| std::array::from_fn(|i| y[i] + dx * k[i]);
    let a = rhs(x, y);
    let b = rhs(x + h / 2.0, shift(a, h / 2.0));
    let c = rhs(x + h / 2.0, shift(b, h / 2.0));
    let d = rhs(x + h, shift(c, h));
    let next = std::array::from_fn(|i| y[i] + h / 6.0 * (a[i] + 2.0 * (b[i] + c[i]) + d[i]));
    assert!(
        next.iter().all(|v| v.is_finite()),
        "nonfinite state after x={x}: {next:?}"
    );
    next
}

#[test]
fn gamma_three_dark_soliton_profile_and_deficit() {
    let params = fluid(3.0);
    let rhs = |_: f64, [f, slope, _]: [f64; 3]| {
        let r = f * f;
        // For gamma=3, p'(rho)/rho is linear, so midpoint quadrature is exact.
        let m = (1.0 + r) / 2.0;
        let enthalpy = (r - 1.0) * tait_dp_drho(m, &params) / m;
        [slope, 2.0 * f * enthalpy, 1.0 - r]
    };
    let h = 2.0 / 4096.0;
    let mut state = [0.0, (2.0_f64 / 3.0).sqrt(), 0.0];
    for step in 1..=4096 {
        state = rk4(f64::from(step - 1) * h, state, h, rhs);
        if step % 2048 == 0 {
            let x = f64::from(step) * h;
            let t = x.tanh();
            let exact_f = SQRT_2 * t / (3.0 - t * t).sqrt();
            let exact_d = 3.0_f64.sqrt() * (exact_f / SQRT_2).asinh();
            let [f, _, deficit] = state;
            assert!(
                (f - exact_f).abs() <= 1e-11,
                "x={x}: f={f}, expected {exact_f}"
            );
            assert!(
                (deficit - exact_d).abs() <= 1e-11,
                "x={x}: D={deficit}, expected {exact_d}"
            );
        }
    }
}

#[test]
fn gamma_two_kink_is_reflectionless_with_exact_transmission_phase() {
    let params = fluid(2.0);
    let right = 18.0;
    let h = 2.0 * right / 65536.0;

    // Analytically H=r-1 and p'=r give 2V=-6 sech²(x). Applying d/dx-j tanh(x)
    // for j=1,2 to a plane wave adds no reflected wave. The asymptotic factors
    // give T=(k+i)(k+2i)/((k-i)(k-2i)), evaluated independently below.
    for (k, expected) in [(1.0_f64, (-0.8, -0.6)), (2.0, (-0.8, 0.6))] {
        let rhs = |x: f64, [re, im, dre, dim]: [f64; 4]| {
            let r = x.tanh().powi(2);
            let enthalpy =
                2.0 * (tait_pressure(r, &params) - tait_pressure(1.0, &params)) / (r + 1.0);
            let v = enthalpy + 2.0 * tait_dp_drho(r, &params) - 2.0;
            let q = 2.0 * v - k * k;
            [dre, dim, q * re, q * im]
        };
        let (sin, cos) = (-k * right).sin_cos();
        let mut state = [cos, sin, -k * sin, k * cos];
        for step in 0..65536 {
            state = rk4(-right + f64::from(step) * h, state, h, rhs);
        }

        let [re, im, dre, dim] = state;
        let reflection = (re - dim / k).hypot(im + dre / k) / 2.0;
        assert!(
            reflection.is_finite() && reflection <= 1e-10,
            "k={k}: |R|={reflection}"
        );

        let a = (re + dim / k) / 2.0;
        let b = (im - dre / k) / 2.0;
        let (s, c) = (k * right).sin_cos();
        let transmission = (c * a + s * b, c * b - s * a);
        let error = (transmission.0 - expected.0).hypot(transmission.1 - expected.1);
        assert!(
            error.is_finite() && error <= 1e-10,
            "k={k}: T={transmission:?}, expected {expected:?}, error={error}"
        );
    }
}
