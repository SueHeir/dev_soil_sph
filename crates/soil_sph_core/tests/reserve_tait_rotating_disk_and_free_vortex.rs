use soil_sph_core::soil_sph_constitutive::newtonian::{
    tait_density_from_pressure, tait_pressure, NewtonianFluidParams,
};
use std::f64::consts::PI;

fn fluid() -> NewtonianFluidParams {
    NewtonianFluidParams {
        rho_0: 1.0,
        gamma: 3.0,
        p_background: 0.0,
        clamp_negative_pressure: false,
        ..NewtonianFluidParams::water(2.0)
    }
}

#[test]
fn rotating_disk_pressure_deficit_matches_radial_force_balance() {
    const PANELS: usize = 1024;
    let params = fluid();
    let pressure = |r: f64| {
        let p = tait_pressure((1.0 + r * r).sqrt(), &params);
        assert!(p.is_finite(), "r={r}, p={p}");
        p
    };
    let rim = pressure(1.0);
    let h = 1.0 / PANELS as f64;
    let mut sum = 0.0;
    for i in 0..=PANELS {
        let r = i as f64 * h;
        let weight = match i {
            0 | PANELS => 1.0,
            _ if i % 2 == 0 => 2.0,
            _ => 4.0,
        };
        sum += weight * 2.0 * PI * r * (rim - pressure(r));
    }
    let deficit = h * sum / 3.0;
    let expected = 4.0 * PI * ((2.0_f64.powf(2.5) - 1.0) / 5.0 - (2.0_f64.powf(1.5) - 1.0) / 3.0);
    assert!(deficit.is_finite());
    assert!(
        (deficit - expected).abs() <= 1e-10,
        "deficit={deficit}, expected={expected}"
    );
}

#[test]
fn free_vortex_is_sonic_at_unit_radius() {
    let params = fluid();
    let mach = |r: f64| {
        let p = (4.0 / 3.0) * ((2.0 - 1.0 / (r * r)).powf(1.5) - 1.0);
        let rho = tait_density_from_pressure(p, &params);
        assert!(rho.is_finite() && rho > 0.0, "r={r}, rho={rho}");
        let c = params.sound_speed_at(rho);
        assert!(c.is_finite() && c > 0.0, "r={r}, c={c}");
        let m = (2.0 / r) / c;
        assert!(m.is_finite(), "r={r}, Mach={m}");
        m
    };
    let (mut lo, mut hi) = (0.8, 2.0);
    assert!(mach(lo) > 1.0);
    assert!(mach(hi) < 1.0);
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        if mach(mid) > 1.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let sonic_radius = (lo + hi) / 2.0;
    assert!(
        (sonic_radius - 1.0).abs() <= 1e-12,
        "sonic radius={sonic_radius}"
    );
}
