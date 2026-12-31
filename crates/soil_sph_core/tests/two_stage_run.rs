//! A later `[[run]]` stage must keep the particles and use its own timestep.

#![cfg(not(feature = "mpi_backend"))]

use soil_sph_core::prelude::*;

const HEAD: &str = r#"
[domain]
x_low = 0.0
x_high = 1.0
y_low = 0.0
y_high = 1.0
z_low = 0.0
z_high = 1.0
boundary_x = "fixed"
boundary_y = "fixed"
boundary_z = "fixed"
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
"#;

fn build(insert: &str, stages: &[(u32, f64)]) -> App {
    let mut config =
        format!("{HEAD}[[sph.insert]]\nmaterial = \"glass\"\nspacing = 0.005\n{insert}");
    for (steps, dt) in stages {
        config += &format!("[[run]]\nsteps = {steps}\ndt = {dt:e}\n");
    }
    let mut app = App::new();
    app.add_resource(Config::from_str(&config));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: None,
    });
    app.add_plugins(CorePlugins).add_plugins(SphDefaultPlugins);
    app
}

fn run(insert: &str, stages: &[(u32, f64)]) -> App {
    let mut app = build(insert, stages);
    app.start();
    app
}

#[test]
fn second_stage_keeps_particles_and_uses_its_own_timestep() {
    let app = run(
        "region_min = [0.10, 0.5, 0.5]\nregion_max = [0.105, 0.505, 0.505]\nvelocity = [1.0, 0.0, 0.0]\n",
        &[(10, 1.0e-3), (10, 1.0e-4)],
    );
    let atoms = app.get_resource_ref::<Atom>().unwrap();
    assert_eq!((atoms.nlocal(), atoms.natoms()), (1, 1));
    assert_eq!(atoms.dt, 1.0e-4);
    let travelled = atoms.pos[0][0] - 0.1025;
    assert!((travelled - 1.1e-2).abs() < 1e-12, "travelled {travelled}");
}

#[test]
fn splitting_a_run_into_stages_changes_nothing() {
    let block =
        "region_min = [0.4, 0.4, 0.4]\nregion_max = [0.42, 0.42, 0.42]\nrest_density = 1530.0\n";
    let state = |stages: &[(u32, f64)]| {
        let app = run(block, stages);
        let atoms = app.get_resource_ref::<Atom>().unwrap();
        let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let sph = registry.expect::<SphAtom>("two_stage_run");
        let mut rows: Vec<_> = (0..atoms.nlocal() as usize)
            .map(|i| (atoms.tag[i], atoms.pos[i], atoms.vel[i], sph.density[i]))
            .collect();
        rows.sort_by_key(|row| row.0);
        rows
    };
    let whole = state(&[(100, 1.0e-6)]);
    assert_eq!(whole.len(), 64);
    assert!(whole.iter().any(|row| row.2 != [0.0; 3]));
    assert_eq!(state(&[(50, 1.0e-6), (50, 1.0e-6)]), whole);
}

#[test]
#[should_panic(expected = "non-finite velocity: tag=1 position=[0.10")]
fn infinite_velocity_from_the_set_up_of_a_later_stage_stops_the_run() {
    let block = "region_min = [0.10, 0.5, 0.5]\nregion_max = [0.105, 0.505, 0.505]\n";
    let mut app = build(block, &[(10, 1.0e-4), (10, 1.0e-4)]);
    app.add_setup_system(
        |mut atoms: ResMut<Atom>, stage: Res<SchedulerManager>| {
            if stage.index == 1 {
                atoms.vel[0][0] = f64::INFINITY;
            }
        },
        ScheduleSetupSet::PostSetup,
    );
    app.start();
}
