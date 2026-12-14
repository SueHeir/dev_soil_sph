use soil_sph_core::prelude::SphRigidBody;

#[track_caller]
fn assert_vector(actual: [f64; 3], expected: [f64; 3]) {
    for (axis, (value, target)) in actual.into_iter().zip(expected).enumerate() {
        assert!(
            value.is_finite() && (value - target).abs() <= 1e-11,
            "axis {axis}: expected {target}, got {value}"
        );
    }
}

#[test]
fn particle_accelerations_recover_applied_force_and_torque() {
    let positions = [
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [0.0, 3.0, 0.0],
        [1.0, 1.0, 2.0],
    ];
    let masses = [1.0, 2.0, 2.0, 3.0];
    let com = [7.0 / 8.0, 9.0 / 8.0, 3.0 / 4.0];
    let force = [3.0, 4.0, -2.0];
    let torque = [-1.0, 5.0, 2.0];
    let mut body = SphRigidBody::from_particles(0, &positions, &masses, [0.0; 3], [1.0, -2.0, 3.0]);
    body.force = force;
    body.torque = torque;
    body.update_accelerations();

    let mut net_force = [0.0; 3];
    let mut net_torque = [0.0; 3];
    for ([x, y, z], mass) in positions.into_iter().zip(masses) {
        let r = [x - com[0], y - com[1], z - com[2]];
        let a = body.point_world_acc(r);
        assert!(a.into_iter().all(f64::is_finite), "offset {r:?}: {a:?}");
        for axis in 0..3 {
            net_force[axis] += mass * a[axis];
        }
        let [rx, ry, rz] = r;
        let [ax, ay, az] = a;
        net_torque[0] += mass * (ry * az - rz * ay);
        net_torque[1] += mass * (rz * ax - rx * az);
        net_torque[2] += mass * (rx * ay - ry * ax);
    }
    assert_vector(net_force, force);
    assert_vector(net_torque, torque);
}

#[test]
fn cyclic_rotation_gives_expected_accelerations_at_antipodes() {
    let mut body = SphRigidBody::new(
        0,
        4.0,
        [2.0, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0, 0.0, 4.0],
        [0.0; 3],
        [0.0; 3],
        [0.5; 4],
        [0.0, 0.0, 2.0],
    );
    body.force = [0.0; 3];
    body.torque = [4.0, 0.0, 0.0];
    body.update_accelerations();

    assert_vector(body.alpha, [1.0, 0.0, 0.0]);
    assert_vector(body.point_world_acc([2.0, 3.0, 1.0]), [-4.0, -11.0, 2.0]);
    assert_vector(body.point_world_acc([-2.0, -3.0, -1.0]), [4.0, 11.0, -2.0]);
}
