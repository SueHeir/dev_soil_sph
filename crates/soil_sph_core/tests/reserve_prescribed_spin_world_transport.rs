use soil_sph_core::prelude::SphRigidBody;
use std::f64::consts::{FRAC_PI_3, FRAC_PI_4};

fn prescribed_body(pos: [f64; 3], vel: [f64; 3], quat: [f64; 4], omega: [f64; 3]) -> SphRigidBody {
    let inertia = [2.0, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0, 0.0, 4.0];
    let mut body = SphRigidBody::new(0, 4.0, inertia, pos, vel, quat, omega);
    body.kinematic = true;
    body.force = [4.0, -3.0, 2.0];
    body.torque = [-2.0, 5.0, 1.0];
    body
}

fn step(body: &mut SphRigidBody, dt: f64) {
    body.initial_integrate(dt);
    body.final_integrate(dt);
}

#[track_caller]
fn assert_close<const N: usize>(actual: [f64; N], expected: [f64; N]) {
    for i in 0..N {
        assert!(
            actual[i].is_finite() && (actual[i] - expected[i]).abs() <= 1e-12,
            "component {i}: got {actual:?}, expected {expected:?}"
        );
    }
}

#[test]
fn world_z_quarter_turn_transports_a_body_point_under_load() {
    let pos = [1.0, 2.0, -1.0];
    let vel = [2.0, -1.0, 3.0];
    let omega = [0.0, 0.0, 2.0];
    let mut body = prescribed_body(pos, vel, [0.5; 4], omega);
    let offset = [2.0, 3.0, 1.0];
    let dt = FRAC_PI_4;

    assert_close(
        body.point_world_pos(offset),
        [pos[0] + 1.0, pos[1] + 2.0, pos[2] + 3.0],
    );
    step(&mut body, dt);

    let rotated = [-2.0, 1.0, 3.0];
    let expected_pos = std::array::from_fn(|i| pos[i] + dt * vel[i] + rotated[i]);
    assert_close(body.point_world_pos(offset), expected_pos);
    assert_close(
        body.point_world_vel(offset),
        [vel[0] - 2.0, vel[1] - 4.0, vel[2]],
    );
    assert_close(body.vel, vel);
    assert_close(body.omega, omega);
    assert_close(body.acc, [0.0; 3]);
    assert_close(body.alpha, [0.0; 3]);
}

#[test]
fn oblique_half_turn_transports_momentum_and_full_turn_restores_it() {
    let w = [1.0, 2.0, 2.0];
    let mut body = prescribed_body([0.0; 3], [0.0; 3], [1.0, 0.0, 0.0, 0.0], w);
    let l0 = [2.0, 6.0, 8.0];
    let dot = w[0] * l0[0] + w[1] * l0[1] + w[2] * l0[2];
    let half_turn = std::array::from_fn(|i| 2.0 * w[i] * dot / 9.0 - l0[i]);

    assert_close(body.angular_momentum(), l0);
    step(&mut body, FRAC_PI_3);
    assert_close(body.angular_momentum(), half_turn);
    assert_close([body.rotational_ke()], [15.0]);

    step(&mut body, FRAC_PI_3);
    assert_close(body.angular_momentum(), l0);
}
