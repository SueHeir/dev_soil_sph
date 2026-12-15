use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_dp_drho, tait_hydrostatic_density, NewtonianFluidParams,
};

fn water(gamma: f64) -> NewtonianFluidParams {
    let mut params = NewtonianFluidParams::water(1.0);
    params.rho_0 = 1.0;
    params.gamma = gamma;
    params.clamp_negative_pressure = false;
    params
}

fn check(quantity: &str, case: f64, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-10,
        "{quantity}={case}: got {actual}, expected {expected}, absolute error {error}"
    );
}

#[test]
fn turning_ray_range_and_time_match_linear_sound_speed_squared() {
    // Positive nodes and weights on [-1, 1]; reflect before mapping to [0, 1].
    const GL16: [(f64, f64); 8] = [
        (0.09501250983763744, 0.1894506104550685),
        (0.2816035507792589, 0.1826034150449236),
        (0.4580167776572274, 0.16915651939500254),
        (0.6178762444026438, 0.14959598881657673),
        (0.755404408355003, 0.12462897125553387),
        (0.8656312023878318, 0.09515851168249278),
        (0.9445750230732326, 0.06225352393864789),
        (0.9894009349916499, 0.027152459411754096),
    ];
    let params = water(1.5);
    let g = 1.0;
    let a = 0.5;
    for p in [0.6_f64, 0.8] {
        let turning_depth = (p.powi(-2) - 1.0) / a;
        let mut range = 0.0;
        let mut time = 0.0;
        for (x, weight) in GL16 {
            for u in [0.5 * (1.0 - x), 0.5 * (1.0 + x)] {
                let z = turning_depth * (1.0 - u * u);
                let rho = tait_hydrostatic_density(z, g, &params);
                let c2 = tait_dp_drho(rho, &params);
                let c = c2.sqrt();
                let dz = 0.5 * weight * (2.0 * turning_depth * u);
                let factor = 2.0 * dz / (1.0 - p * p * c2).sqrt();
                range += factor * p * c;
                time += factor / c;
            }
        }
        let expected_range = 2.0 * (p.acos() + p * (1.0 - p * p).sqrt()) / (a * p * p);
        check("range at p", p, range, expected_range);
        check("time at p", p, time, 4.0 * p.acos() / (a * p));
    }
}

#[test]
fn isothermal_potential_and_flux_match_cutoff_modes() {
    let params = water(1.0);
    let g = 2.0;
    let depth = 2.0_f64;
    let steps = 4096;
    let h = depth / f64::from(steps);
    for (q, u, du) in [
        (0.75, (depth / 2.0).cosh(), 0.5 * (depth / 2.0).sinh()),
        (1.0, 1.0, 0.0),
        (2.0, depth.cos(), -depth.sin()),
    ] {
        let rhs = |z: f64, f: f64, j: f64| {
            let rho = tait_hydrostatic_density(z, g, &params);
            let c2 = tait_dp_drho(rho, &params);
            (j / rho, -q * rho * f / c2)
        };
        let (mut f, mut j) = (1.0, -1.0);
        for i in 0..steps {
            let z = f64::from(i) * h;
            let half = h / 2.0;
            let (f1, j1) = rhs(z, f, j);
            let (f2, j2) = rhs(z + half, f + half * f1, j + half * j1);
            let (f3, j3) = rhs(z + half, f + half * f2, j + half * j2);
            let (f4, j4) = rhs(z + h, f + h * f3, j + h * j3);
            f += h * (f1 + 2.0 * f2 + 2.0 * f3 + f4) / 6.0;
            j += h * (j1 + 2.0 * j2 + 2.0 * j3 + j4) / 6.0;
        }
        check("scaled potential at q", q, depth.exp() * f, u);
        check("scaled flux at q", q, (-depth).exp() * j, du - u);
    }
}
