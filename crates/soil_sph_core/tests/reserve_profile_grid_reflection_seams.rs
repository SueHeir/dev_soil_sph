use soil_sph_core::free_surface::ProfileGrid;

#[test]
fn seams_belong_to_the_right_bin_and_exterior_points_clamp() {
    let grid = ProfileGrid::new(3.0, 0.75, 8);
    let offset = 1.0 / 16.0;
    for (seam, expected) in [
        (-3.0, [0, 0, 0]),
        (-2.25, [0, 1, 1]),
        (-1.5, [1, 2, 2]),
        (-0.75, [2, 3, 3]),
        (0.0, [3, 4, 4]),
        (0.75, [4, 5, 5]),
        (1.5, [5, 6, 6]),
        (2.25, [6, 7, 7]),
        (3.0, [7, 7, 7]),
    ] {
        let actual = [seam - offset, seam, seam + offset].map(|x| grid.bin_of(x));
        assert_eq!(actual, expected, "seam at x = {seam}");
    }
}

#[test]
fn reflected_centers_recover_the_exact_second_moment() {
    let dx = 0.75;
    let grid = ProfileGrid::new(3.0, dx, 8);
    let centers: [f64; 8] = std::array::from_fn(|i| grid.bin_center(i));
    for i in 0..4 {
        assert_eq!(centers[i], -centers[7 - i], "reflection of bin {i}");
    }

    let midpoint_sum = dx * centers.iter().map(|x| x * x).sum::<f64>();
    let integral = (3.0_f64.powi(3) - (-3.0_f64).powi(3)) / 3.0;
    assert_eq!(midpoint_sum + 8.0 * dx.powi(3) / 12.0, integral);
}
