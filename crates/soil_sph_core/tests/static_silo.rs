//! A bed at rest between frozen side walls must damp a sideways sway, not amplify it.

#![cfg(not(feature = "mpi_backend"))]

use soil_sph_core::prelude::*;
use std::any::TypeId;

const SEED: f64 = 1.0e-6;

/// Row-averaged sideways velocity (rms over rows) and the largest velocity component.
fn sway_and_peak(app: &App, spacing: f64) -> (f64, f64) {
    let atoms = app.get_resource_ref::<Atom>().unwrap();
    let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
    let sph = registry.expect::<SphAtom>("sway_and_peak");
    let mut rows = std::collections::BTreeMap::<i64, (f64, f64)>::new();
    let mut peak = 0.0f64;
    for i in 0..atoms.nlocal() as usize {
        if sph.is_boundary[i] <= 0.5 {
            let row = rows.entry((atoms.pos[i][2] / spacing).floor() as i64);
            let sum = row.or_default();
            sum.0 += atoms.vel[i][0];
            sum.1 += 1.0;
            peak = atoms.vel[i].iter().fold(peak, |m, v| m.max(v.abs()));
        }
    }
    let square: f64 = rows.values().map(|(v, n)| (v / n).powi(2)).sum();
    ((square / rows.len() as f64).sqrt(), peak)
}

/// Sway and peak velocity after `time` in a `width` x `height` silo seeded with a sway of `SEED`.
fn silo(width: f64, height: f64, spacing: f64, mu_s: f64, time: f64) -> (f64, f64) {
    let (wall, depth, eps) = (3.0 * spacing, 3.0 * spacing, 1.0e-8);
    let dt = 5.0e-3 * spacing;
    let block = |x: [f64; 2], z: [f64; 2], extra: &str| {
        format!(
            "[[sph.insert]]\nmaterial = \"grain\"\nregion_min = [{}, 0.0, {}]\n\
             region_max = [{}, {}, {}]\nspacing = {spacing}\n{extra}\n",
            x[0],
            z[0],
            x[1] + eps,
            depth + eps,
            z[1] + eps
        )
    };
    let side = [-wall, height + 2.0 * spacing];
    let config = format!(
        r#"
[domain]
x_low = {x_low}
x_high = {x_high}
y_low = 0.0
y_high = {depth}
z_low = {x_low}
z_high = {z_high}
boundary_x = "fixed"
boundary_y = "periodic"
boundary_z = "fixed"
[neighbor]
newton = false
skin_fraction = 1.2
bin_size = {bin}
[gravity]
gz = -9.81
[[sph.materials]]
name = "grain"
mu_s = {mu_s}
mu_2 = {mu_2}
i0 = 0.28
rho_s = 2500.0
rho_c = 1500.0
bulk_modulus = 3.75e6
poisson = 0.3
d = 0.5e-3
{floor}{left}{right}{bed}
[[run]]
steps = 1000000000
thermo = 1000000000
dt = {dt:e}
"#,
        x_low = -wall - spacing,
        x_high = width + wall + spacing,
        z_high = height + 4.0 * spacing,
        bin = 3.12 * spacing,
        mu_2 = mu_s + 0.26,
        floor = block([0.0, width], [-wall, 0.0], "frozen = true"),
        left = block([-wall, 0.0], side, "frozen = true"),
        right = block([width, width + wall], side, "frozen = true"),
        bed = block([0.0, width], [0.0, height], "hydrostatic_init = true"),
    );
    let mut app = App::new();
    app.add_resource(Config::from_str(&config));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: None,
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app.prepare();
    {
        let cell = app.get_mut_resource(TypeId::of::<Atom>()).unwrap();
        let mut guard = cell.borrow_mut();
        let atoms = guard.downcast_mut::<Atom>().unwrap();
        for i in 0..atoms.nlocal() as usize {
            let [x, _, z] = atoms.pos[i];
            if x > 0.0 && x < width && z > 0.0 {
                atoms.vel[i][0] = SEED * (std::f64::consts::PI * z / height).sin();
            }
        }
    }
    for _ in 0..(time / dt).round() as usize {
        app.run();
    }
    sway_and_peak(&app, spacing)
}

/// Friction too high to yield, so that plastic dissipation cannot hide the instability.
#[test]
fn elastic_silo_damps_a_sideways_sway() {
    let (sway, _) = silo(0.02, 0.06, 0.005, 50.0, 0.04);
    assert!(
        sway < 0.1 * SEED,
        "sway grew from {SEED:.0e} to {sway:.1e} m/s"
    );
}

/// Long static hold at two spacings: `cargo test --release --test static_silo -- --ignored`.
#[test]
#[ignore = "about two hours in release"]
fn tall_silo_stays_at_rest_for_one_second() {
    for spacing in [0.005, 0.0025] {
        let (sway, peak) = silo(0.04, 0.16, spacing, 0.38, 1.0);
        assert!(
            sway < 0.1 * SEED && peak < 1.0e-5,
            "spacing {spacing}: sway {sway:.1e} m/s, peak {peak:.1e} m/s"
        );
    }
}
