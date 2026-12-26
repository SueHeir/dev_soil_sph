use soil_sph_core::{prelude::*, soil_sph_atom::sph_insert_atoms};

fn insert_block(max: [f64; 3], spacing: f64, density: f64) -> App {
    let mut app = App::new();
    let mut domain = Domain::new();
    domain.sub_domain_low = [0.0; 3];
    domain.sub_domain_high = [4.0; 3];
    app.add_resource(domain);
    app.add_resource(Atom::new());
    app.add_resource(AtomDataRegistry::new());
    soil_core::register_atom_data!(&mut app, SphAtom::new());

    let mut table = SphMaterialTable::new();
    let glass = MaterialParams::glass_beads_v0();
    assert_ne!(glass.rho_c, density);
    table.add("glass", glass);
    app.add_resource(table);
    app.add_resource(SphConfig {
        insert: Some(vec![SphInsertConfig {
            material: "glass".into(),
            region_min: [1.0; 3],
            region_max: max,
            spacing,
            rest_density: Some(density),
            velocity: None,
            h_factor: None,
            frozen: None,
            initial_temperature: None,
            boundary_velocity: None,
            hydrostatic_init: None,
            wall_friction: None,
        }]),
        ..Default::default()
    });
    app.add_update_system(sph_insert_atoms, ParticleSimScheduleSet::PreForce);
    app.organize_systems();
    app.run();
    app
}

fn check_block(app: &App, mut expected: Vec<[f64; 3]>, cell_mass: f64, total_mass: f64) {
    let atoms = app.get_resource_ref::<Atom>().unwrap();
    let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
    let sph = registry.expect::<SphAtom>("check_block");
    assert_eq!(atoms.natoms(), expected.len() as u64);
    assert_eq!(atoms.nlocal() as usize, expected.len());
    let mut positions = atoms.pos.to_vec();
    positions.sort_by(|a, b| a.partial_cmp(b).unwrap());
    expected.sort_by(|a, b| a.partial_cmp(b).unwrap());
    assert_eq!(positions, expected);
    for masses in [&atoms.mass[..], &sph.particle_mass[..]] {
        assert_eq!(masses, vec![cell_mass; expected.len()]);
        assert_eq!(masses.iter().sum::<f64>(), total_mass);
    }
}

#[test]
fn thin_y_uses_full_cells_and_discards_three_quarters_of_an_x_cell() {
    let app = insert_block([1.6875, 1.125, 1.5], 0.25, 1280.0);
    check_block(
        &app,
        vec![
            [1.125, 1.0625, 1.125],
            [1.125, 1.0625, 1.375],
            [1.375, 1.0625, 1.125],
            [1.375, 1.0625, 1.375],
        ],
        1280.0 / 64.0,
        80.0,
    );
}

#[test]
fn thin_z_centers_one_layer_with_three_full_y_cells() {
    let app = insert_block([1.5, 2.875, 1.125], 0.5, 960.0);
    check_block(
        &app,
        vec![
            [1.25, 1.25, 1.0625],
            [1.25, 1.75, 1.0625],
            [1.25, 2.25, 1.0625],
        ],
        960.0 / 8.0,
        360.0,
    );
}
