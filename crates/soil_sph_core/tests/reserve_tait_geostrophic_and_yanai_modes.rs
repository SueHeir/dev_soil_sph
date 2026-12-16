use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_density_from_pressure, tait_dp_drho, NewtonianFluidParams,
};
use std::array::from_fn;
use std::f64::consts::TAU;

fn fluid() -> NewtonianFluidParams {
    NewtonianFluidParams {
        rho_0: 1.0,
        gamma: 3.0,
        p_background: 1.0 / 3.0,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(1.0)
    }
}

#[track_caller]
fn assert_close(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-11,
        "expected {expected}, got {actual}, absolute error {error:e}"
    );
}

fn rk4<const N: usize>(
    mut state: [f64; N],
    end: f64,
    steps: u32,
    rhs: impl Fn(f64, [f64; N]) -> [f64; N],
) -> [f64; N] {
    let h = end / f64::from(steps);
    for i in 0..steps {
        let x = f64::from(i) * h;
        let stage = |k: [f64; N], dx: f64| from_fn(|j| state[j] + dx * k[j]);
        let k1 = rhs(x, state);
        let k2 = rhs(x + h / 2.0, stage(k1, h / 2.0));
        let k3 = rhs(x + h / 2.0, stage(k2, h / 2.0));
        let k4 = rhs(x + h, stage(k3, h));
        state = from_fn(|j| state[j] + h * (k1[j] + 2.0 * (k2[j] + k3[j]) + k4[j]) / 6.0);
    }
    state
}

#[test]
fn rotating_acoustic_period_recovers_geostrophic_mean() {
    let params = fluid();
    let rho = tait_density_from_pressure(8.0 / 3.0, &params);
    let c = tait_dp_drho(rho, &params);
    assert_close(rho, 2.0);
    assert_close(c, 4.0);

    let (f, k) = (3.0, 2.0);
    let period = TAU / 5.0;
    let [u, v, p, int_u, int_v, int_p] = rk4(
        [0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
        period,
        4096,
        |_, [u, v, p, ..]| [f * v + k * p, -f * u, -k * c * u, u, v, p],
    );
    assert_close(u, 0.0);
    assert_close(v, 0.0);
    assert_close(p, 1.0);

    // The mean satisfies 3v + 2P = 0 and the invariant 3P - 8v = 3.
    assert_close(int_u / period, 0.0);
    assert_close(int_v / period, -6.0 / 25.0);
    assert_close(int_p / period, 9.0 / 25.0);
}

#[test]
fn yanai_shooting_recovers_gaussian_ground_state() {
    let c = tait_dp_drho(2.0, &fluid());
    assert_close(c, 4.0);
    let shoot = |omega: f64| {
        let [v, dv] = rk4([1.0, 0.0], 3.0, 2048, |y, [v, dv]| {
            [dv, (y * y / c + 1.0 + 1.0 / omega - omega * omega / c) * v]
        });
        let residual = dv + 1.5 * v;
        assert!(residual.is_finite(), "nonfinite residual at omega={omega}");
        (residual, v)
    };

    let (mut lo, mut hi) = (2.5, 3.0);
    assert!(shoot(lo).0 > 0.0);
    assert!(shoot(hi).0 < 0.0);
    for _ in 0..55 {
        let mid = (lo + hi) / 2.0;
        let residual = shoot(mid).0;
        if residual > 0.0 {
            lo = mid;
        } else if residual < 0.0 {
            hi = mid;
        } else {
            lo = mid;
            hi = mid;
        }
    }
    let omega = (lo + hi) / 2.0;
    assert_close(omega, 1.0 + 3.0_f64.sqrt());
    assert_close(shoot(omega).1, (-9.0_f64 / 4.0).exp());
}
