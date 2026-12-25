//! The velocity gradient gathered from particles must rotate stress with the body.

use soil_sph_core::prelude::*;

const OMEGA: f64 = 10.0;
const DT: f64 = 1.0e-6;
const S_XX: f64 = 1000.0;

fn spin_about_z(mut atoms: ResMut<Atom>, registry: Res<AtomDataRegistry>) {
    let mut sph = registry.expect_mut::<SphAtom>("stress_rotation");
    for i in 0..atoms.nlocal() as usize {
        let [x, y, _] = atoms.pos[i];
        atoms.vel[i] = [-OMEGA * (y - 0.03), OMEGA * (x - 0.03), 0.0];
        sph.dev_stress_elastic[i] = [S_XX, -S_XX, 0.0, 0.0, 0.0, 0.0];
    }
}

#[test]
fn spinning_block_turns_its_stress_the_same_way() {
    let config = format!(
        r#"
[domain]
x_low = 0.0
x_high = 0.06
y_low = 0.0
y_high = 0.06
z_low = 0.0
z_high = 0.06
boundary_x = "fixed"
boundary_y = "fixed"
boundary_z = "fixed"
[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.02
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
region_min = [0.0, 0.0, 0.0]
region_max = [0.06, 0.06, 0.06]
spacing = 0.005
rest_density = 1515.0
[[run]]
name = "spin"
steps = 1
dt = {DT:e}
"#
    );
    let mut app = App::new();
    app.add_resource(Config::from_str(&config));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: None,
    });
    app.add_plugins(CorePlugins).add_plugins(SphDefaultPlugins);
    app.add_setup_system(spin_about_z, ScheduleSetupSet::PostSetup);
    app.start();

    let atoms = app.get_resource_ref::<Atom>().unwrap();
    let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
    let sph = registry.expect::<SphAtom>("stress_rotation");
    let mut interior = 0;
    for i in 0..atoms.nlocal() as usize {
        if atoms.pos[i].iter().any(|x| (x - 0.03).abs() > 0.015) {
            continue;
        }
        interior += 1;
        let ratio = sph.dev_stress_elastic[i][3] / (2.0 * S_XX * OMEGA * DT);
        assert!(
            (ratio - 1.0).abs() < 0.05,
            "s_xy is {ratio:.3} of the rotated value"
        );
    }
    assert_eq!(interior, 6 * 6 * 6);
}
