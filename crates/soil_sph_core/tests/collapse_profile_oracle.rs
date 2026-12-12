use soil_sph_core::free_surface::{
    accumulate_surface_profile, contiguous_toe, outermost_toe, ProfileGrid,
};

#[test]
fn asymmetric_bin_maxima_exclude_boundaries_and_survive_every_split() {
    let grid = ProfileGrid::new(2.0, 0.5, 8);
    let pos = [
        [-1.75, 0.0, 0.25],
        [-0.25, 0.0, 1.5],
        [0.0, 0.0, 0.75],
        [1.25, 0.0, 64.0],
        [0.875, 0.0, 0.5],
        [-0.5, 0.0, 0.25],
        [0.25, 0.0, 1.0],
        [-0.125, 0.0, 32.0],
        [1.875, 0.0, 0.125],
    ];
    let boundary = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.5, 1.0, 0.0];
    let profile = |range: std::ops::Range<usize>| {
        let mut heights = [0.0; 8];
        accumulate_surface_profile(
            &grid,
            0.125,
            &pos[range.clone()],
            &[[0.0; 3]; 9][range.clone()],
            &[1.0; 9][range.clone()],
            &boundary[range.clone()],
            &[0.0; 9][range.clone()],
            range.len(),
            &mut heights,
        );
        heights
    };

    let serial = profile(0..pos.len());
    assert_eq!(serial, [0.375, 0.0, 0.0, 1.625, 1.125, 0.625, 0.0, 0.25]);
    for split in 1..pos.len() {
        let left = profile(0..split);
        let right = profile(split..pos.len());
        let merged: [f64; 8] = std::array::from_fn(|i| left[i].max(right[i]));
        assert_eq!(merged, serial, "split at particle {split}");
    }
}

#[test]
fn toe_bridges_one_low_bin_but_not_two_on_either_side() {
    let grid = ProfileGrid::new(3.0, 0.5, 12);
    let threshold = 0.5;
    let mut heights = [
        0.0, 0.0, 0.0, 0.0, 0.75, 1.0, 1.5, 1.0, 0.25, threshold, 0.875, threshold,
    ];
    for (bridge, expected) in [(threshold, 2.75), (0.25, 0.75)] {
        heights[9] = bridge;
        for _ in 0..2 {
            assert_eq!(
                contiguous_toe(&heights, grid.span, grid.dx, threshold),
                expected
            );
            assert_eq!(outermost_toe(&heights, grid.span, grid.dx, threshold), 2.75);
            heights.reverse();
        }
    }
}
