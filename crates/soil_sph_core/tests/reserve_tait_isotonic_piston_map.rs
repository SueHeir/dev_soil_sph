use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_dp_drho, tait_pressure, NewtonianFluidParams,
};
use std::array::from_fn;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};

const STEPS: usize = 8192;
const H: f64 = FRAC_PI_2 / STEPS as f64;

fn fluid() -> NewtonianFluidParams {
    NewtonianFluidParams {
        rho_0: 1.0,
        gamma: 3.0,
        p_background: 1.0,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(3.0_f64.sqrt())
    }
}

fn checked<const N: usize>(state: [f64; N]) -> [f64; N] {
    assert!(
        state[0] > 0.0 && state.iter().all(|s| s.is_finite()),
        "invalid state: {state:?}"
    );
    state
}

fn rk4<const N: usize>(y: [f64; N], rhs: impl Fn([f64; N]) -> [f64; N]) -> [f64; N] {
    let stage = |dt: f64, k: [f64; N]| checked(from_fn(|i| y[i] + dt * k[i]));
    let k1 = rhs(checked(y));
    let k2 = rhs(stage(H / 2.0, k1));
    let k3 = rhs(stage(H / 2.0, k2));
    let k4 = rhs(stage(H, k3));
    checked(from_fn(|i| {
        y[i] + H / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
    }))
}

fn close(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-9,
        "actual={actual}, expected={expected}, error={error}"
    );
}

#[test]
fn pressure_orbit_matches_ermakov_pinney_and_returns_at_pi() {
    let params = fluid();
    for (a, b) in [(1.25, -0.5), (0.75, 0.25)] {
        let mut state = [a, b];
        for quarter in 1..=4 {
            for _ in 0..STEPS / 2 {
                state = rk4(state, |[x, v]| [v, tait_pressure(1.0 / x, &params) - x]);
            }
            let (sin, cos) = (quarter as f64 * FRAC_PI_4).sin_cos();
            close(
                state[0].powi(2),
                (a * cos + b * sin).powi(2) + (sin / a).powi(2),
            );
        }
        close(state[0], a);
        close(state[1], b);
    }
}

#[test]
fn pressure_tangents_match_half_period_jacobian_at_rest() {
    let params = fluid();
    for a in [1.5, 0.8] {
        let mut state = [a, 0.0, 1.0, 0.0, 0.0, 1.0];
        for _ in 0..STEPS {
            state = rk4(state, |[x, v, xa, va, xb, vb]| {
                let rho = 1.0 / x;
                let slope = -(1.0 + tait_dp_drho(rho, &params) / (x * x));
                [
                    v,
                    tait_pressure(rho, &params) - x,
                    va,
                    slope * xa,
                    vb,
                    slope * xb,
                ]
            });
        }
        let [_, _, xa, va, xb, vb] = state;
        close(xa, -1.0 / (a * a));
        close(va, 0.0);
        close(xb, 0.0);
        close(vb, -a * a);
    }
}
