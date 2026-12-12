use soil_sph_core::free_surface::{accumulate_surface_profile, ProfileGrid};

const SEED: [f64; 6] = [8.0, 1.0, 0.5, -2.0, 3.0, 6.0];
const ENVELOPE: [f64; 6] = [8.0, 4.25, 3.75, -0.75, 3.0, 6.0];

fn add_batch_a(grid: &ProfileGrid, profile: &mut [f64]) {
    let sample = accumulate_surface_profile(
        grid,
        0.25,
        &[
            [-2.5, 0.0, 5.0],
            [-1.5, 0.0, 4.0],
            [-0.5, 0.0, 3.25],
            [0.5, 0.0, -1.0],
        ],
        &[
            [1.0, 0.0, 0.0],
            [0.0, 2.0, 0.0],
            [0.0, 0.0, -3.0],
            [1.0, 2.0, 2.0],
        ],
        &[2.0, 1.0, 2.0, 1.0],
        &[0.0; 4],
        &[0.0; 4],
        4,
        profile,
    );
    assert_eq!(sample.n_mobile, 4);
    assert_eq!(sample.kinetic_energy, 16.5);
}

fn add_batch_b(grid: &ProfileGrid, profile: &mut [f64]) {
    let sample = accumulate_surface_profile(
        grid,
        0.75,
        &[
            [-1.5, 0.0, 3.0],
            [-0.5, 0.0, 3.0],
            [1.5, 0.0, -2.0],
            [2.5, 0.0, 20.0],
        ],
        &[
            [2.0, 0.0, 0.0],
            [0.0, -1.0, 0.0],
            [0.0, 0.0, 2.0],
            [9.0, 0.0, 0.0],
        ],
        &[3.0, 2.0, 2.0, 1.0],
        &[0.0, 0.0, 0.0, 1.0],
        &[0.0; 4],
        4,
        profile,
    );
    assert_eq!(sample.n_mobile, 3);
    assert_eq!(sample.kinetic_energy, 11.0);
}

#[test]
fn incremental_envelope_preserves_taller_bins_and_negative_tops() {
    let grid = ProfileGrid::new(3.0, 1.0, SEED.len());
    let mut profile = SEED;
    add_batch_a(&grid, &mut profile);
    assert_eq!(profile, [8.0, 4.25, 3.5, -0.75, 3.0, 6.0]);
    add_batch_b(&grid, &mut profile);
    assert_eq!(profile, ENVELOPE);
}

#[test]
fn reversed_batches_keep_the_same_envelope_and_call_local_samples() {
    let grid = ProfileGrid::new(3.0, 1.0, SEED.len());
    let mut profile = SEED;
    add_batch_b(&grid, &mut profile);
    assert_eq!(profile, [8.0, 3.75, 3.75, -2.0, 3.0, 6.0]);
    add_batch_a(&grid, &mut profile);
    assert_eq!(profile, ENVELOPE);
}
