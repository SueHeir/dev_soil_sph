use soil_sph_core::prelude::*;

const CHANNEL: &str = r#"
[comm]
processors_x = 1
processors_y = 1
processors_z = 1

[domain]
x_low = -0.0625
x_high = 0.125
y_low = -0.0625
y_high = 0.125
z_low = -0.0625
z_high = 0.125
boundary_x = "fixed"
boundary_y = "fixed"
boundary_z = "fixed"

[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.05

[sph]
[[sph.fluids]]
name = "water"
rho_0 = 1000.0
c_0 = 10.0
gamma = 7.0
mu = 0.001
no_slip_walls = true

[[sph.insert]]
material = "water"
region_min = [0.0, 0.0, -0.03125]
region_max = [0.0625, 0.03125, 0.0]
spacing = 0.015625
rest_density = 1002.0
frozen = true

[[sph.insert]]
material = "water"
region_min = [0.0, 0.0, 0.046875]
region_max = [0.0625, 0.03125, 0.0625]
spacing = 0.015625
rest_density = 1004.0
frozen = true
boundary_velocity = [0.02, 0.0, 0.0]

[[run]]
name = "ledger"
steps = 4
dt = 1.0e-5
"#;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Inventory {
    count: usize,
    mass: f64,
}

impl Inventory {
    fn block(cells: [usize; 3], spacing: f64, density: f64) -> Self {
        let count = cells.into_iter().product();
        Self {
            count,
            mass: count as f64 * density * spacing.powi(3),
        }
    }

    fn plus(self, other: Self) -> Self {
        Self {
            count: self.count + other.count,
            mass: self.mass + other.mass,
        }
    }

    fn record(&mut self, mass: f64) {
        self.count += 1;
        self.mass += mass;
    }
}

#[derive(Debug, Default, PartialEq)]
struct Ledger {
    mobile: Inventory,
    floor: Inventory,
    moving: Inventory,
    boundary: Inventory,
    total: Inventory,
}

fn local_inventory(atoms: &Atom, registry: &AtomDataRegistry) -> Ledger {
    let sph = registry.expect::<SphAtom>("mass_boundary_ledger");
    let mut ledger = Ledger::default();
    for i in 0..atoms.nlocal() as usize {
        assert!(!atoms.is_ghost[i]);
        let mass = sph.particle_mass[i];
        assert_eq!(atoms.mass[i], mass);
        ledger.total.record(mass);
        match sph.is_boundary[i] {
            0.0 => ledger.mobile.record(mass),
            1.0 => {
                assert_eq!(sph.boundary_vel[i], [0.0; 3]);
                ledger.floor.record(mass);
                ledger.boundary.record(mass);
            }
            2.0 => {
                assert_eq!(sph.boundary_vel[i], [0.02, 0.0, 0.0]);
                ledger.moving.record(mass);
                ledger.boundary.record(mass);
            }
            flag => panic!("unexpected boundary flag {flag} at local index {i}"),
        }
    }
    ledger
}

#[derive(Default)]
struct Samples {
    setup: Option<Ledger>,
    steps: usize,
}

fn capture_setup(atoms: Res<Atom>, registry: Res<AtomDataRegistry>, mut samples: ResMut<Samples>) {
    samples.setup = Some(local_inventory(&atoms, &registry));
}

fn count_step(mut samples: ResMut<Samples>) {
    samples.steps += 1;
}

fn check_channel(fluid: &str, mobile: Inventory) {
    let floor = Inventory::block([4, 2, 2], 1.0 / 64.0, 1002.0);
    let moving = Inventory::block([4, 2, 1], 1.0 / 64.0, 1004.0);
    let boundary = floor.plus(moving);
    let expected = Ledger {
        mobile,
        floor,
        moving,
        boundary,
        total: mobile.plus(boundary),
    };

    let mut app = App::new();
    app.add_resource(Config::from_str(&format!("{CHANNEL}{fluid}")));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: None,
    });
    app.add_plugins(CorePlugins).add_plugins(SphDefaultPlugins);
    app.add_resource(Samples::default());
    app.add_setup_system(capture_setup, ScheduleSetupSet::PostSetup);
    app.add_update_system(count_step, ParticleSimScheduleSet::PostFinalIntegration);
    app.start();

    let samples = app.get_resource_ref::<Samples>().unwrap();
    assert_eq!(samples.setup.as_ref(), Some(&expected), "setup");
    assert_eq!(samples.steps, 4);
    let atoms = app.get_resource_ref::<Atom>().unwrap();
    let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
    assert_eq!(
        local_inventory(&atoms, &registry),
        expected,
        "after four steps"
    );
    assert_eq!(
        app.get_resource_ref::<SphPlateForce>().unwrap().n,
        moving.count
    );
}

#[test]
fn channel_excludes_both_walls_from_mobile_mass() {
    check_channel(
        r#"
[[sph.insert]]
material = "water"
region_min = [0.0, 0.0, 0.0]
region_max = [0.0625, 0.03125, 0.046875]
spacing = 0.015625
"#,
        Inventory::block([4, 2, 3], 1.0 / 64.0, 1000.0),
    );
}

#[test]
fn refined_fluid_layer_contributes_its_own_cell_mass() {
    check_channel(
        r#"
[[sph.insert]]
material = "water"
region_min = [0.0, 0.0, 0.0]
region_max = [0.0625, 0.03125, 0.03125]
spacing = 0.015625

[[sph.insert]]
material = "water"
region_min = [0.0, 0.0, 0.03125]
region_max = [0.0625, 0.03125, 0.046875]
spacing = 0.0078125
h_factor = 2.6
rest_density = 1001.0
"#,
        Inventory::block([4, 2, 2], 1.0 / 64.0, 1000.0).plus(Inventory::block(
            [8, 4, 2],
            1.0 / 128.0,
            1001.0,
        )),
    );
}
