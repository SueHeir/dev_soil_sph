use soil_sph_core::free_surface::arrest_time;

const TIMES: [f64; 9] = [0.0, 0.125, 0.5, 0.75, 1.625, 2.0, 3.25, 4.0, 6.5];
const REACH: [f64; 9] = [10.0, 12.5, 14.0, 11.0, 19.0, 13.0, 16.0, 18.0, 18.0];
const FIRST_SAMPLES: [(f64, usize); 5] = [(0.25, 1), (0.375, 2), (0.5, 2), (0.75, 4), (1.0, 4)];

#[test]
fn first_sample_counts_even_when_the_front_immediately_recoils() {
    for (fraction, index) in FIRST_SAMPLES {
        let time = arrest_time(&TIMES, &REACH, 10.0, 18.0, fraction);
        assert_eq!(time, TIMES[index], "fraction {fraction}");
    }
}

#[test]
fn unit_changes_preserve_first_sample_indices() {
    let convert = |x: f64| 3.0 * x + 7.0;
    let converted = REACH.map(convert);
    let scaled_times = TIMES.map(|t| 8.0 * t);

    for (fraction, index) in FIRST_SAMPLES {
        for times in [&TIMES, &scaled_times] {
            let time = arrest_time(times, &converted, convert(10.0), convert(18.0), fraction);
            assert_eq!(time, times[index], "fraction {fraction}");
        }
    }
}
