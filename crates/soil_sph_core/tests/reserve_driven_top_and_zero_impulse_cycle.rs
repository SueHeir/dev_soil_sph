use soil_sph_core::prelude::SphRigidBody;
use std::f64::consts::TAU;

const ZERO: [f64; 3] = [0.0; 3];

fn body([x, y, z]: [f64; 3], omega: [f64; 3]) -> SphRigidBody {
    SphRigidBody::new(
        0,
        1.0,
        [x, 0.0, 0.0, 0.0, y, 0.0, 0.0, 0.0, z],
        ZERO,
        ZERO,
        [1.0, 0.0, 0.0, 0.0],
        omega,
    )
}

#[track_caller]
fn check_finite(body: &SphRigidBody, point: [f64; 3]) {
    assert!(body.quat.into_iter().all(f64::is_finite));
    for v in [
        body.pos,
        body.vel,
        body.acc,
        body.alpha,
        body.omega,
        body.angular_momentum(),
        body.point_world_pos(point),
    ] {
        assert!(v.into_iter().all(f64::is_finite), "nonfinite vector: {v:?}");
    }
}

#[track_caller]
fn check(actual: [f64; 3], expected: [f64; 3], tol: f64) {
    for (a, e) in actual.into_iter().zip(expected) {
        assert!(
            (a - e).abs() <= tol,
            "actual {actual:?}, expected {expected:?}, tolerance {tol:e}"
        );
    }
}

#[test]
fn driven_top_tracks_precessing_symmetry_axis() {
    const DT: f64 = 1.0 / 8192.0;
    const POINT: [f64; 3] = [1.0, 0.0, 0.0];
    let mut top = body([3.0, 2.0, 2.0], [1.0, 0.0, 1.0]);
    let torque = |t: f64| [-3.0 * t.sin(), 3.0 * t.cos(), 0.0];

    for step in 1..=16384 {
        let t = f64::from(step - 1) * DT;
        top.torque = torque(t);
        top.initial_integrate(DT);
        check_finite(&top, POINT);
        top.torque = torque(t + DT);
        top.final_integrate(DT);
        check_finite(&top, POINT);

        if step % 4096 == 0 {
            // Rz(t) Rx(t) gives world spin Z + Rz(t)X. These axes have inertias 2 and 3.
            let (s, c) = (t + DT).sin_cos();
            check(top.point_world_pos(POINT), [c, s, 0.0], 1e-8);
            check(top.omega, [c, s, 1.0], 1e-8);
            check(top.angular_momentum(), [3.0 * c, 3.0 * s, 2.0], 1e-8);
        }
    }
}

#[test]
fn zero_impulse_pulses_compose_world_quarter_turns() {
    const DT: f64 = 1.0 / 1024.0;
    const POINT: [f64; 3] = [1.0, 2.0, 3.0];
    let mut rotor = body([1.0; 3], ZERO);

    // Each triangular spin pulse has area pi/2, so each turn permutes signed coordinates.
    for (axis, expected) in [
        ([1.0, 0.0, 0.0], [1.0, -3.0, 2.0]),
        ([0.0, 1.0, 0.0], [2.0, -3.0, -1.0]),
        ([-1.0, 0.0, 0.0], [2.0, -1.0, 3.0]),
        ([0.0, -1.0, 0.0], [-3.0, -1.0, 2.0]),
    ] {
        for step in 0..1024 {
            let amplitude = if step < 512 { TAU } else { -TAU };
            let torque = axis.map(|x| amplitude * x);
            rotor.torque = torque;
            rotor.initial_integrate(DT);
            check_finite(&rotor, POINT);
            rotor.torque = torque;
            rotor.final_integrate(DT);
            check_finite(&rotor, POINT);
        }
        check(rotor.angular_momentum(), ZERO, 1e-10);
        check(rotor.omega, ZERO, 1e-10);
        check(rotor.point_world_pos(POINT), expected, 1e-10);
    }
}
