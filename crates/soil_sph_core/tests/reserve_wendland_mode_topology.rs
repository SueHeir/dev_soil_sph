use soil_sph_core::soil_sph_kernel::Kernel::Dim3;

fn axial_gradient(dx: f64) -> f64 {
    Dim3.grad_w([dx, 0.0, 0.0], 1.0)[0]
}

fn bisect_maximum(slope: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    assert!(slope(lo) > 0.0 && slope(hi) < 0.0);
    for _ in 0..48 {
        let mid = (lo + hi) / 2.0;
        let s = slope(mid);
        assert!(s.is_finite());
        if s > 0.0 {
            lo = mid;
        } else if s < 0.0 {
            hi = mid;
        } else {
            return mid;
        }
    }
    (lo + hi) / 2.0
}

#[test]
fn equal_kernels_have_two_axial_maxima_and_a_central_minimum() {
    let slope = |x| axial_gradient(x + 0.75) + axial_gradient(x - 0.75);
    let value = |x: f64| Dim3.w((x + 0.75).abs(), 1.0) + Dim3.w((x - 0.75).abs(), 1.0);
    let delta = 1e-5;
    assert!(slope(0.0).abs() < 1e-11);
    assert!(slope(-delta) < 0.0 && slope(delta) > 0.0);

    let peak = (25.0_f64 / 48.0).sqrt();
    for (lo, hi, expected) in [(-0.75, -0.4, -peak), (0.4, 0.75, peak)] {
        let x = bisect_maximum(slope, lo, hi);
        assert!(
            (x - expected).abs() < 1e-11,
            "peak at {x}, expected {expected}"
        );
        assert!(slope(x - delta) > 0.0 && slope(x + delta) < 0.0);
        assert!(value(x) > value(0.0));
    }
}

#[test]
fn unequal_kernels_lose_two_left_half_stationary_points_across_the_fold() {
    let d = 1.25_f64;
    let ratio = |x| Dim3.dw_dr(x, 1.0) / Dim3.dw_dr(d - x, 1.0);
    let step = 1e-5;
    let slope = |x| (ratio(x + step) - ratio(x - step)) / (2.0 * step);
    let fold = bisect_maximum(slope, 0.1, 0.5);

    // At a double root, (3 - d) u (d - u) = d (1 - d/2).
    let u = (d - (d * d - 4.0 * d * (1.0 - d / 2.0) / (3.0 - d)).sqrt()) / 2.0;
    assert!((fold - u).abs() < 1e-8, "fold at {fold}, expected {u}");
    assert!(slope(fold - step) > 0.0 && slope(fold + step) < 0.0);
    let critical_weight = ratio(u);
    assert!(
        (critical_weight - 1.344_386_395_006_620_8).abs() < 1e-11,
        "R(u) = {critical_weight}"
    );

    const N: u32 = 16_384;
    for (m, expected) in [(1.2, 2), (1.5, 0)] {
        let mut previous = None;
        let mut changes = 0;
        for i in 1..N {
            let x = (d / 2.0) * f64::from(i) / f64::from(N);
            let gradient = axial_gradient(x) + m * axial_gradient(x - d);
            assert!(gradient.is_finite());
            if gradient != 0.0 {
                let positive = gradient > 0.0;
                if previous == Some(!positive) {
                    changes += 1;
                }
                previous = Some(positive);
            }
        }
        assert_eq!(changes, expected, "sign changes for m = {m}");
    }
}
