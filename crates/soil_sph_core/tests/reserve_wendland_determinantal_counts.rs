use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

fn k(x: f64, y: f64) -> f64 {
    const A: f64 = 21.0 / (16.0 * PI);
    Kernel::Dim3.w((x - y).abs(), 1.0) / (2.0 * A)
}

fn gauss12(lo: f64, hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    const POSITIVE: [(f64, f64); 6] = [
        (0.125_233_408_511_468_9, 0.249_147_045_813_402_8),
        (0.367_831_498_998_180_2, 0.233_492_536_538_354_8),
        (0.587_317_954_286_617_5, 0.203_167_426_723_065_9),
        (0.769_902_674_194_304_7, 0.160_078_328_543_346_2),
        (0.904_117_256_370_474_9, 0.106_939_325_995_318_4),
        (0.981_560_634_246_719_2, 0.047_175_336_386_511_83),
    ];
    let mid = (lo + hi) / 2.0;
    let half = (hi - lo) / 2.0;
    let mut sum = 0.0;
    for (node, weight) in POSITIVE {
        let offset = half * node;
        sum += weight * (f(mid - offset) + f(mid + offset));
    }
    half * sum
}

#[test]
fn third_factorial_moment_on_unit_interval() {
    let d = k(0.0, 0.0);
    let moment = gauss12(0.0, 1.0, |x1| {
        gauss12(x1, 1.0, |x2| {
            let a = k(x1, x2);
            gauss12(x2, 1.0, |x3| {
                let b = k(x1, x3);
                let c = k(x2, x3);
                6.0 * (d * d * d + 2.0 * a * b * c - d * (a * a + b * b + c * c))
            })
        })
    });

    // Expand K(r) = (2-r)^4 (1+2r)/32 in successive gaps u,v.
    // Each u^i v^j integrates over the ordered simplex to i! j! / (i+j+3)!.
    let expected = 237_426_433.0 / 60_222_210_048.0;
    assert!(
        (moment - expected).abs() <= 2e-12,
        "third factorial moment: {moment}"
    );
}

#[test]
fn reduced_palm_count_given_both_endpoints() {
    let left = k(0.0, 0.0);
    let right = k(1.0, 1.0);
    let cross = k(0.0, 1.0);
    let det = left * right - cross * cross;
    let count = gauss12(0.0, 1.0, |x| {
        let u = k(0.0, x);
        let v = k(1.0, x);
        let correction = (right * u * u - 2.0 * cross * u * v + left * v * v) / det;
        k(x, x) - correction
    });

    // Exact polynomial integrals on [0,1]: K(x)^2 gives 11663/101376
    // and K(x) K(1-x) gives 16285/202752, with K(0)=1/2 and K(1)=3/32.
    let expected = 66_887.0 / 782_496.0;
    assert!(
        (count - expected).abs() <= 2e-12,
        "reduced Palm count: {count}"
    );
}
