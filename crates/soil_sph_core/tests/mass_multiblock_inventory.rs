use soil_sph_core::prelude::*;

const LEFT_COUNT: usize = 2 * 3 * 2;
const RIGHT_COUNT: usize = 3 * 2 * 4;
const LEFT_MASS: f64 = 1024.0 * (0.25 * 0.25 * 0.25);
const RIGHT_MASS: f64 = 512.0 * (0.125 * 0.125 * 0.125);

fn inserted_blocks() -> App {
    let mut app = App::new();
    app.add_resource(Config::from_str(
        r#"
[comm]
processors_x = 1
processors_y = 1
processors_z = 1

[domain]
x_low = 0.0
x_high = 4.0
y_low = 0.0
y_high = 2.0
z_low = 0.0
z_high = 2.0
boundary_x = "fixed"
boundary_y = "fixed"
boundary_z = "fixed"

[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 1.0

[[sph.fluids]]
name = "light"
rho_0 = 512.0
c_0 = 20.0
mu = 0.001

[[sph.fluids]]
name = "dense"
rho_0 = 1024.0
c_0 = 20.0
mu = 0.001

[[sph.insert]]
material = "dense"
region_min = [0.5, 0.5, 0.5]
region_max = [1.0, 1.25, 1.0]
spacing = 0.25

[[sph.insert]]
material = "light"
region_min = [3.0, 0.5, 0.5]
region_max = [3.375, 0.75, 1.0]
spacing = 0.125

[[run]]
name = "inventory"
steps = 0
dt = 0.0001
"#,
    ));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: None,
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphAtomPlugin)
        .add_plugins(SphAtomInsertPlugin);
    app.start();
    app
}

#[test]
fn each_block_has_its_own_particle_and_total_mass() {
    let app = inserted_blocks();
    let atoms = app.get_resource_ref::<Atom>().unwrap();
    let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
    let sph = registry.expect::<SphAtom>("block inventory");
    let mut counts = [0; 2];
    let mut atom_mass = [0.0; 2];
    let mut sph_mass = [0.0; 2];

    for i in 0..atoms.nlocal() as usize {
        let x = atoms.pos[i][0];
        let (block, expected) = if (0.5..1.0).contains(&x) {
            (0, LEFT_MASS)
        } else if (3.0..3.375).contains(&x) {
            (1, RIGHT_MASS)
        } else {
            panic!("particle {i} outside both blocks at x={x}");
        };
        assert_eq!(atoms.mass[i], expected, "Atom.mass[{i}]");
        assert_eq!(sph.particle_mass[i], expected, "SphAtom.particle_mass[{i}]");
        assert_eq!(atoms.inv_mass[i], 1.0 / expected, "Atom.inv_mass[{i}]");
        counts[block] += 1;
        atom_mass[block] += atoms.mass[i];
        sph_mass[block] += sph.particle_mass[i];
    }

    assert_eq!(counts, [LEFT_COUNT, RIGHT_COUNT]);
    let totals = [
        LEFT_COUNT as f64 * LEFT_MASS,
        RIGHT_COUNT as f64 * RIGHT_MASS,
    ];
    assert_eq!(atom_mass, totals);
    assert_eq!(sph_mass, totals);
}

#[test]
fn combined_inventory_matches_both_fluid_volumes() {
    let app = inserted_blocks();
    let atoms = app.get_resource_ref::<Atom>().unwrap();
    let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
    let sph = registry.expect::<SphAtom>("combined inventory");
    let n = atoms.nlocal() as usize;
    assert_eq!(n, LEFT_COUNT + RIGHT_COUNT);
    assert_eq!(atoms.natoms(), (LEFT_COUNT + RIGHT_COUNT) as u64);

    let expected = 1024.0 * (0.5 * 0.75 * 0.5) + 512.0 * (0.375 * 0.25 * 0.5);
    assert_eq!(atoms.mass[..n].iter().sum::<f64>(), expected);
    assert_eq!(sph.particle_mass[..n].iter().sum::<f64>(), expected);
}
