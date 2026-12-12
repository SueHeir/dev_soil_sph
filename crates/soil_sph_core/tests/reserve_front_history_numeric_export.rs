use grass_app::prelude::*;
use soil_core::{Atom, AtomDataRegistry, CommResource, ParticleStore};
use soil_sph_atom::SphAtom;
use soil_sph_core::free_surface::{FreeSurfaceProfileConfig, FreeSurfaceProfiler, ProfileGrid};

fn recorded_history() -> FreeSurfaceProfiler {
    let mut app = App::new();
    app.add_resource(Atom::new());
    app.add_resource(AtomDataRegistry::new());
    soil_core::register_atom_data!(&mut app, SphAtom::new());
    let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
    let cell = app.resource_cell(std::any::TypeId::of::<Atom>()).unwrap();
    let mut resource = cell.borrow_mut();
    let atoms = resource.downcast_mut::<Atom>().unwrap();
    atoms.dt = 0.5;
    let mut store = ParticleStore::new(atoms, &registry);
    for _ in 0..3 {
        store.push_default_local(3).unwrap();
    }
    let sph = registry.expect::<SphAtom>("history fixture");
    let comm = CommResource(Box::new(soil_core::SingleProcessComm::default()));
    let mut profiler = FreeSurfaceProfiler::default();
    profiler.configure(FreeSurfaceProfileConfig {
        grid: ProfileGrid::new(6.0, 1.0, 12),
        surface_offset: 0.25,
        toe_threshold: 1.0,
        time_ref: 4.0,
        sample_interval_steps: 1,
        initial_snapshot: None,
        snapshots: vec![],
        history_capacity: 3,
    });

    atoms.mass[0] = 2.0;
    atoms.mass[1] = 4.0;
    atoms.mass[2] = 6.0;
    atoms.pos[0] = [0.25, 0.0, 1.75];
    atoms.pos[1] = [1.25, 0.0, 3.75];
    atoms.pos[2] = [2.75, 0.0, 0.25];
    atoms.vel[0] = [3.0, 4.0, 0.0];
    atoms.vel[1] = [0.0, 0.0, -2.0];
    atoms.vel[2] = [1.0, 0.0, 0.0];
    profiler.capture_initial(atoms, &sph, &comm);

    atoms.pos[0][2] = 2.75;
    atoms.pos[1] = [2.25, 0.0, 4.75];
    atoms.pos[2][0] = 3.75;
    atoms.vel[0] = [0.0, 1.0, 0.0];
    atoms.vel[1] = [-3.0, 0.0, 0.0];
    profiler.advance(atoms, &sph, &comm);

    atoms.pos[0][2] = 1.0;
    atoms.pos[1] = [1.75, 0.0, 2.25];
    atoms.pos[2][0] = -3.25;
    atoms.vel[2] = [0.0, 0.0, 4.0];
    profiler.advance(atoms, &sph, &comm);
    profiler
}

fn rows(csv: &str) -> Vec<[f64; 9]> {
    let mut lines = csv.lines();
    assert_eq!(
        lines.next(),
        Some("t,t_over_tref,x_front,front_reach,dx_norm,h_center,h_max,max_speed,ke")
    );
    lines
        .map(|line| {
            line.split(',')
                .map(|field| field.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap()
        })
        .collect()
}

#[test]
fn initial_and_advanced_rows_match_particle_states() {
    let profiler = recorded_history();
    // Half-masses 1, 2, 3 weight squared speeds: 25+8+3, 1+18+3, 1+18+48.
    assert_eq!(
        rows(&profiler.history_csv(2.0)),
        [
            [0.0, 0.0, 1.5, 2.75, -0.25, 2.0, 4.0, 5.0, 36.0],
            [0.5, 0.125, 2.5, 3.75, 0.25, 3.0, 5.0, 3.0, 22.0],
            [1.0, 0.25, 1.5, 3.25, -0.25, 1.25, 2.5, 4.0, 67.0],
        ]
    );
}

#[test]
fn changing_reference_length_only_rescales_front_displacement() {
    let profiler = recorded_history();
    let mut expected = rows(&profiler.history_csv(2.0));
    assert_eq!(expected.len(), 3);
    for (row, dx_norm) in expected.iter_mut().zip([-0.625, -0.375, -0.625]) {
        assert_ne!(row[4], dx_norm);
        row[4] = dx_norm;
    }
    assert_eq!(rows(&profiler.history_csv(4.0)), expected);
}
