use soil_sph_core::free_surface::{accumulate_surface_profile, ProfileGrid, SurfaceSample};

#[test]
fn only_mobile_rows_in_the_owned_prefix_contribute() {
    let grid = ProfileGrid::new(2.0, 1.0, 4);
    let mut profile = [0.0; 4];
    let pos = [
        [-1.5, 0.0, 2.0],
        [1.75, 0.0, 100.0],
        [0.5, 0.0, 3.0],
        [-1e9, 0.0, 1e9],
    ];
    let vel = [
        [3.0, 4.0, 0.0],
        [100.0, 0.0, 0.0],
        [0.0, 0.0, 2.0],
        [1e9, 0.0, 0.0],
    ];
    let mass = [2.0, 100.0, 3.0, 1e9];
    let boundary = [0.5, 0.5 + f64::EPSILON, 0.0, 0.0];
    let temperature = [320.0, 900.0, 280.0, 1e9];

    let sample = accumulate_surface_profile(
        &grid,
        0.25,
        &pos,
        &vel,
        &mass,
        &boundary,
        &temperature,
        3,
        &mut profile,
    );

    assert_eq!(sample.n_mobile, 2);
    assert_eq!(sample.max_temperature, 320.0);
    assert_eq!(sample.front_reach, 1.5);
    assert_eq!(sample.max_speed, 5.0);
    assert_eq!(sample.kinetic_energy, 25.0 + 6.0);
    assert_eq!(profile, [2.25, 0.0, 3.25, 0.0]);
}

#[test]
fn zero_owned_rows_leave_the_seeded_profile_unchanged() {
    let grid = ProfileGrid::new(1.0, 1.0, 2);
    let seed = [1.5, 2.5];
    let mut profile = seed;

    let sample = accumulate_surface_profile(
        &grid,
        0.25,
        &[[0.5, 0.0, 10.0]],
        &[[3.0, 4.0, 0.0]],
        &[2.0],
        &[0.0],
        &[320.0],
        0,
        &mut profile,
    );

    assert_eq!(sample, SurfaceSample::default());
    assert_eq!(profile, seed);
}
