use grass_app::prelude::*;
use soil_core::*;
use soil_sph_atom::{SphAtomInsertPlugin, SphAtomPlugin};
use soil_sph_physics::SphPhysicsPlugin;

fn setup_pair(h_factor: f64, material: &str) {
    let mut app = App::new();
    app.add_resource(Config::from_str(&format!(
        r#"
[domain]
x_low = 0.0
x_high = 0.2
y_low = 0.0
y_high = 0.2
z_low = 0.0
z_high = 0.2
[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.04
[[sph.materials]]
name = "grain"
mu_s = 0.38
mu_2 = 0.64
i0 = 0.28
rho_s = 2500.0
rho_c = 1500.0
bulk_modulus = 3.75e6
poisson = 0.3
d = 0.5e-3
[[sph.fluids]]
name = "water"
rho_0 = 1000.0
c_0 = 20.0
mu = 0.001
[[sph.insert]]
material = "grain"
region_min = [0.08, 0.08, 0.08]
region_max = [0.09, 0.09, 0.09]
spacing = 0.01
h_factor = 1.3
[[sph.insert]]
material = "{material}"
region_min = [0.09, 0.08, 0.08]
region_max = [0.10, 0.09, 0.09]
spacing = 0.01
h_factor = {h_factor}
[[run]]
steps = 1
thermo = 1
dt = 1.0e-6
"#
    )));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: Some(env!("CARGO_TARGET_TMPDIR").into()),
    });
    app.add_plugins(InputPlugin)
        .add_plugins(CommunicationPlugin)
        .add_plugins(DomainPlugin)
        .add_plugins(NeighborPlugin)
        .add_plugins(GroupPlugin)
        .add_plugins(RunPlugin)
        .add_plugins(soil_print::PrintPlugin)
        .add_plugins(SphAtomPlugin)
        .add_plugins(SphAtomInsertPlugin)
        .add_plugins(SphPhysicsPlugin);
    app.start();
    assert_eq!(app.get_resource_ref::<Atom>().unwrap().nlocal(), 2);
}

#[test]
#[should_panic(expected = "mixed smoothing lengths")]
fn rejects_mixed_h() {
    setup_pair(2.6, "grain");
}

#[test]
#[should_panic(expected = "mixed material models")]
fn rejects_granular_newtonian_pair() {
    setup_pair(1.3, "water");
}

#[test]
fn accepts_uniform_pair_with_unused_fluid() {
    setup_pair(1.3, "grain");
}
