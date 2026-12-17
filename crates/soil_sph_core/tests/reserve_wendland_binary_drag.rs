//! Mathematical crosscheck of the 3D kernel as an isotropic velocity density.
//! The rational references come from expanding p(r) = 42r²(1-r)⁴(1+4r)
//! independently of Kernel::w and integrating each monomial x^k as
//! (b^(k+1) - a^(k+1))/(k+1) on each interval. In the outer drag branch,
//! the r² factor in p cancels the denominator r before integration.

use soil_sph_core::soil_sph_kernel::Kernel;
use std::f64::consts::PI;

fn p(r: f64) -> f64 {
    4.0 * PI * r * r * Kernel::Dim3.w(r, 0.5)
}

fn simpson(a: f64, b: f64, panels: u32, f: impl Fn(f64) -> f64) -> f64 {
    let h = (b - a) / f64::from(panels);
    let mut sum = f(a) + f(b);
    for i in 1..panels {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * f(a + f64::from(i) * h);
    }
    sum * h / 3.0
}

fn check(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 2e-11,
        "actual={actual}, expected={expected}, absolute error={error:e}"
    );
}

#[test]
fn independent_relative_speed_moments_and_collision_weighting() {
    // Order the speeds as r >= rt, doubling by symmetry with Jacobian r.
    // Averaging (1+t²-2tμ)^(n/2) over uniform μ in [-1,1] gives A_n(t).
    let moment = |n: i32, angular_average: fn(f64) -> f64| {
        2.0 * simpson(0.0, 1.0, 512, |r| {
            p(r) * r.powi(n + 1) * simpson(0.0, 1.0, 512, |t| p(r * t) * angular_average(t))
        })
    };
    let first = moment(1, |t| 1.0 + t * t / 3.0);
    let third = moment(3, |t| 1.0 + 2.0 * t * t + t.powi(4) / 5.0);
    check(first, 7771.0 / 13260.0);
    check(third, 16277.0 / 53295.0);
    check(third / first, 846404.0 / 1624139.0);
}

#[test]
fn longitudinal_quadratic_drag_at_fixed_projectile_speeds() {
    // For g = |v e_z - U|, d(g³/3)/dv = g(v-U_z). Differentiate the angular
    // mean max(v,r)³ A_3(min(v,r)/max(v,r))/3 on either side of r = v.
    for (v, expected) in [
        (0.25_f64, 78386113.0 / 519045120.0),
        (0.75, 23829391.0 / 34603008.0),
        (1.5, 42439.0 / 17820.0),
    ] {
        let split = v.min(1.0);
        let mut drag = simpson(0.0, split, 2048, |r| {
            p(r) * (v * v + 2.0 * r * r / 3.0 - r.powi(4) / (15.0 * v * v))
        });
        if split < 1.0 {
            drag += simpson(split, 1.0, 2048, |r| {
                p(r) * (4.0 * v * r / 3.0 + 4.0 * v.powi(3) / (15.0 * r))
            });
        }
        check(drag, expected);
    }
}
