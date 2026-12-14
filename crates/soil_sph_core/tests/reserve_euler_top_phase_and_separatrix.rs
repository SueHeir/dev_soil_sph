use soil_sph_core::soil_sph_physics::SphRigidBody;

fn check_body_omega(
    [ix, iy, iz]: [f64; 3],
    initial_omega: [f64; 3],
    expected: impl Fn(f64) -> [f64; 3],
) {
    const DT: f64 = 1.0 / 1024.0;
    let mut body = SphRigidBody::new(
        1,
        1.0,
        [ix, 0.0, 0.0, 0.0, iy, 0.0, 0.0, 0.0, iz],
        [0.0; 3],
        [0.0; 3],
        [1.0, 0.0, 0.0, 0.0],
        initial_omega,
    );
    body.apply_gravity = false;

    for t in [0.5, 1.0, 1.5, 2.0] {
        for _ in 0..512 {
            body.initial_integrate(DT);
            body.final_integrate(DT);
        }

        let r = body.rotation_matrix();
        let [wx, wy, wz] = body.omega;
        for (i, target) in expected(t).into_iter().enumerate() {
            let actual = r[i] * wx + r[i + 3] * wy + r[i + 6] * wz;
            assert!(
                actual.is_finite() && (actual - target).abs() <= 1e-9,
                "t={t}, body omega[{i}]: expected {target}, got {actual}"
            );
        }
    }
}

#[test]
fn symmetric_top_phase() {
    check_body_omega([2.0, 2.0, 3.0], [1.0, 0.0, 2.0], |t| {
        [t.cos(), t.sin(), 2.0]
    });
}

#[test]
fn asymmetric_top_separatrix() {
    let a = 3.0_f64.sqrt();
    let c = 1.5_f64.sqrt();
    check_body_omega([2.0, 3.0, 4.0], [a, 0.0, c], |t| {
        let u = t / 2.0_f64.sqrt();
        [a / u.cosh(), 2.0 * u.tanh(), c / u.cosh()]
    });
}
