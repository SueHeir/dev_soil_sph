use soil_sph_core::soil_sph_constitutive::{update_stress, MaterialParams};

const RHO: f64 = 2.0;
const INITIAL: [f64; 6] = [0.0, 0.0, 0.0, 0.5, 0.0, 0.0];

fn material() -> MaterialParams {
    MaterialParams {
        rho_c: 1.0,
        rho_s: 4.0,
        d: 0.5,
        i0: 1.0,
        k_bulk: 1.0,
        g_shear: 1.0,
        mu_s: 0.25,
        mu_2: 0.75,
        ..MaterialParams::glass_beads_v0()
    }
}

#[test]
fn relaxation_converges_at_first_order_to_the_continuous_clock() {
    let params = material();
    let residuals = [256, 512, 1024].map(|steps| {
        let dt = 0.25 / f64::from(steps);
        let mut stress = INITIAL;
        for step in 1..=steps {
            let previous = stress[3];
            stress = update_stress(&stress, &[0.0; 9], RHO, dt, &params).dev_stress;
            let s = stress[3];
            assert!(
                0.25 < s && s < previous,
                "step {step}/{steps}: {previous} -> {s}"
            );
        }

        // Integrate ds/dt = -(s - 0.25)/(0.75 - s) from s(0) = 0.5.
        let s = stress[3];
        let elapsed = 0.5 * (0.25 / (s - 0.25)).ln() - (0.5 - s);
        let residual = (elapsed - 0.25).abs();
        assert!(residual < 0.0006, "{steps} steps: residual {residual}");
        residual
    });

    for pair in residuals.windows(2) {
        let ratio = pair[0] / pair[1];
        assert!(
            (1.98..=2.02).contains(&ratio),
            "ratio {ratio}, residuals {residuals:?}"
        );
    }
}

#[test]
fn quarter_turn_orbit_accumulates_four_units_of_plastic_strain_per_cycle() {
    const DT: f64 = 1.0;
    const TOL: f64 = 1e-11;
    let params = material();
    let mut stress = INITIAL;
    let mut target = (0.5, 0.0);

    for cycle in 1..=3 {
        let mut strain = 0.0;
        let (mut lxy, mut lxz) = (-0.5 / 2.0, 1.5 / 2.0);
        for turn in 1..=4 {
            let gradient = [0.0, lxy, lxz, lxy, 0.0, 0.0, lxz, 0.0, 0.0];
            let out = update_stress(&stress, &gradient, RHO, DT, &params);
            stress = out.dev_stress;
            target = (-target.1, target.0);
            let expected = [0.0, 0.0, 0.0, target.0, target.1, 0.0];
            for (actual, want) in stress.into_iter().zip(expected) {
                assert!(
                    (actual - want).abs() <= TOL,
                    "cycle {cycle}, turn {turn}: {stress:?} vs {expected:?}"
                );
            }
            assert!(
                (out.gamma_dot_p - 1.0).abs() <= TOL,
                "cycle {cycle}, turn {turn}: rate {}",
                out.gamma_dot_p
            );
            strain += out.gamma_dot_p * DT;
            (lxy, lxz) = (-lxz, lxy);
        }
        assert!(
            (strain - 4.0).abs() <= TOL,
            "cycle {cycle}: strain {strain}"
        );
    }
}
