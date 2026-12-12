use soil_sph_core::prelude::*;

const DX: f64 = 0.125;
const RHO_0: f64 = 960.0;
const CELL_VOLUME: f64 = DX * DX * DX;
const LAYERS: usize = 4;
const PER_LAYER: usize = 3 * 2;

fn column() -> App {
    let mut app = App::new();
    app.add_resource(Config::from_str(
        r#"
[comm]
processors_x = 1
processors_y = 1
processors_z = 1

[domain]
x_low = -0.5
x_high = 1.0
y_low = -0.5
y_high = 1.0
z_low = -0.5
z_high = 1.0
boundary_x = "fixed"
boundary_y = "fixed"
boundary_z = "fixed"

[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.4

[[sph.fluids]]
name = "fluid"
rho_0 = 960.0
c_0 = 20.0
gamma = 2.0
mu = 0.001
delta_sph = 0.0

[[sph.insert]]
material = "fluid"
region_min = [0.0, 0.0, 0.0]
region_max = [0.375, 0.25, 0.5]
spacing = 0.125
hydrostatic_init = true

[[run]]
name = "initial"
steps = 0
dt = 0.0001
"#,
    ));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: None,
    });
    app.add_plugins(CorePlugins).add_plugins(SphDefaultPlugins);
    app.start();
    app
}

#[test]
fn compressed_particles_keep_reference_mass() {
    let app = column();
    let atoms = app.get_resource_ref::<Atom>().unwrap();
    let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
    let sph = registry.expect::<SphAtom>("reference mass");
    assert_eq!(atoms.nlocal() as usize, LAYERS * PER_LAYER);
    for i in 0..atoms.nlocal() as usize {
        let depth = 0.5 - atoms.pos[i][2];
        // For gamma = 2 the hydrostatic Tait profile is linear in depth.
        let expected_density = RHO_0 * (1.0 + 9.81 * depth / 400.0);
        assert!(
            (sph.density[i] - expected_density).abs() < 1e-10,
            "particle {i}"
        );
        assert_eq!(atoms.mass[i], RHO_0 * CELL_VOLUME);
        assert_eq!(sph.particle_mass[i], RHO_0 * CELL_VOLUME);
    }
}

#[test]
fn compressed_density_overcounts_lattice_mass_by_depth() {
    let app = column();
    let atoms = app.get_resource_ref::<Atom>().unwrap();
    let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
    let sph = registry.expect::<SphAtom>("layer totals");
    let mut counts = [0; LAYERS];
    let mut mass = [0.0; LAYERS];
    let mut density_volume = [0.0; LAYERS];
    for i in 0..atoms.nlocal() as usize {
        let z = atoms.pos[i][2];
        let k = (z / DX) as usize;
        assert_eq!(z, (k as f64 + 0.5) * DX);
        counts[k] += 1;
        mass[k] += atoms.mass[i];
        density_volume[k] += sph.density[i] * CELL_VOLUME;
    }

    let layer_mass = PER_LAYER as f64 * RHO_0 * CELL_VOLUME;
    for k in 0..LAYERS {
        assert_eq!(counts[k], PER_LAYER);
        assert_eq!(mass[k], layer_mass);
        assert!(density_volume[k] > mass[k], "layer {k}");
    }
    assert!(density_volume.windows(2).all(|pair| pair[0] > pair[1]));
    let total = mass.iter().sum::<f64>();
    assert_eq!(total, RHO_0 * 0.375 * 0.25 * 0.5);
    assert!(density_volume.iter().sum::<f64>() > total);
}
