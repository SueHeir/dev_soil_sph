//! An application without the output plugin must run, and still stop on a non-finite velocity.

#![cfg(not(feature = "mpi_backend"))]

use soil_sph_core::prelude::*;

const CONFIG: &str = r#"
[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.1
[[sph.materials]]
name = "glass"
mu_s = 0.38
mu_2 = 0.64
i0 = 0.28
rho_s = 2500.0
rho_c = 1500.0
bulk_modulus = 3.75e6
poisson = 0.3
d = 0.5e-3
[[sph.insert]]
material = "glass"
spacing = 0.005
region_min = [0.4, 0.4, 0.4]
region_max = [0.42, 0.42, 0.42]
[[run]]
steps = 5
dt = 1.0e-6
"#;

fn run(force: f64) {
    let mut app = App::new();
    app.add_resource(Config::from_str(CONFIG));
    app.add_resource(Input { filename: String::new(), output_dir: None });
    app.add_plugins(soil_core::CommunicationPlugin)
        .add_plugins(soil_core::DomainPlugin)
        .add_plugins(soil_core::NeighborPlugin)
        .add_plugins(soil_core::GroupPlugin)
        .add_plugins(soil_core::RunPlugin)
        .add_plugins(SphDefaultPlugins);
    app.add_update_system(
        move |mut atoms: ResMut<Atom>| atoms.force[0][0] += force,
        ParticleSimScheduleSet::PostForce,
    );
    app.start();
    assert_eq!(app.get_resource_ref::<RunState>().unwrap().total_cycle, 5);
}

#[test]
fn a_finite_run_ends() {
    run(0.0);
}

#[test]
#[should_panic(expected = "non-finite velocity")]
fn a_nan_force_stops_the_run() {
    run(f64::NAN);
}
