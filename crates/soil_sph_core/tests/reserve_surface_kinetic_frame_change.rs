use soil_sph_core::free_surface::{accumulate_surface_profile, ProfileGrid, SurfaceSample};

const MASS: [f64; 3] = [1.0, 2.0, 5.0];
const VELOCITY: [[f64; 3]; 3] = [[-5.0, 2.0, 1.0], [2.0, -3.0, 2.0], [1.0, 1.0, -2.0]];

fn sample(velocity: &[[f64; 3]; 3]) -> SurfaceSample {
    accumulate_surface_profile(
        &ProfileGrid::new(1.0, 2.0, 1),
        0.0,
        &[[0.0, 0.0, 1.0]; 3],
        velocity,
        &MASS,
        &[0.0; 3],
        &[0.0; 3],
        MASS.len(),
        &mut [0.0],
    )
}

fn momentum() -> [f64; 3] {
    std::array::from_fn(|axis| (0..MASS.len()).map(|i| MASS[i] * VELOCITY[i][axis]).sum())
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

#[test]
fn kinetic_energy_splits_into_center_of_mass_and_pairwise_motion() {
    let total_mass: f64 = MASS.iter().sum();
    let p = momentum();
    let center_energy = dot(p, p) / (2.0 * total_mass);
    let mut pair_sum = 0.0;
    for i in 0..MASS.len() {
        for j in i + 1..MASS.len() {
            let dv = std::array::from_fn(|axis| VELOCITY[i][axis] - VELOCITY[j][axis]);
            pair_sum += MASS[i] * MASS[j] * dot(dv, dv);
        }
    }
    assert_eq!(
        sample(&VELOCITY).kinetic_energy,
        center_energy + pair_sum / (2.0 * total_mass)
    );
}

#[test]
fn common_boost_shifts_energy_and_changes_the_fastest_particle() {
    let boost = [3.0, -2.0, 1.0];
    let boosted = VELOCITY.map(|v| std::array::from_fn(|axis| v[axis] + boost[axis]));
    let before = sample(&VELOCITY);
    let after = sample(&boosted);
    let total_mass: f64 = MASS.iter().sum();
    let expected_delta = dot(boost, momentum()) + 0.5 * total_mass * dot(boost, boost);
    assert_eq!(after.kinetic_energy - before.kinetic_energy, expected_delta);

    // Squared speeds change from [30, 17, 6] to [8, 59, 18].
    assert_eq!(before.max_speed, 30.0_f64.sqrt());
    assert_eq!(after.max_speed, 59.0_f64.sqrt());
}
