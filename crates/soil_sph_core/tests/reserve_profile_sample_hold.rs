use soil_core::{Atom, AtomDataRegistry, CommResource, ParticleStore, SingleProcessComm};
use soil_sph_atom::SphAtom;
use soil_sph_core::free_surface::{FreeSurfaceProfileConfig, FreeSurfaceProfiler, ProfileGrid};

fn trace(mut check: impl FnMut(usize, &FreeSurfaceProfiler)) {
    let mut atoms = Atom::new();
    atoms.dt = 0.25;
    let mut registry = AtomDataRegistry::new();
    registry.register_for_atoms(SphAtom::new(), &atoms).unwrap();
    ParticleStore::new(&mut atoms, &registry)
        .push_default_local(1)
        .unwrap();
    registry.expect_mut::<SphAtom>("fixture").is_boundary[0] = 0.0;
    let sph = registry.expect::<SphAtom>("fixture");
    let comm = CommResource(Box::new(SingleProcessComm::default()));
    let mut profiler = FreeSurfaceProfiler::default();
    profiler.configure(FreeSurfaceProfileConfig {
        grid: ProfileGrid::new(2.0, 1.0, 4),
        surface_offset: 0.25,
        toe_threshold: 0.5,
        time_ref: 1.0,
        sample_interval_steps: 2,
        initial_snapshot: Some("initial".into()),
        snapshots: vec![],
        history_capacity: 3,
    });

    atoms.pos[0] = [-0.25, 0.0, 2.0];
    profiler.capture_initial(&atoms, &sph, &comm);
    check(0, &profiler);
    let moves = [(-1.875, 9.0), (1.25, 3.0), (-1.75, 8.0), (0.75, 1.0)];
    for (i, (x, z)) in moves.into_iter().enumerate() {
        atoms.pos[0] = [x, 0.0, z];
        profiler.advance(&atoms, &sph, &comm);
        check(i + 1, &profiler);
    }
}

#[test]
fn last_profile_holds_between_samples_and_clears_vacated_bins() {
    let initial = [0.0, 2.25, 0.0, 0.0];
    let second = [0.0, 0.0, 0.0, 3.25];
    let fourth = [0.0, 0.0, 1.25, 0.0];
    let expected = [initial, initial, second, second, fourth];
    trace(|step, profiler| {
        assert_eq!(profiler.last_profile(), expected[step], "step {step}");
    });
}

#[test]
fn initial_snapshot_stays_frozen_and_history_only_records_sampled_positions() {
    trace(|step, profiler| {
        let snapshots = profiler.snapshots();
        assert_eq!(snapshots.label, ["initial"]);
        assert_eq!(snapshots.t, [0.0]);
        assert_eq!(snapshots.profile(0), [0.0, 2.25, 0.0, 0.0], "step {step}");

        let history = profiler.history();
        let rows = [1, 1, 2, 2, 3][step];
        assert_eq!(history.t, [0.0, 0.5, 1.0][..rows], "step {step}");
        assert_eq!(history.h_max, [2.25, 3.25, 1.25][..rows], "step {step}");
        assert_eq!(history.h_center, [2.25, 0.0, 1.25][..rows], "step {step}");
        assert_eq!(
            history.front_reach,
            [0.25, 1.25, 0.75][..rows],
            "step {step}"
        );
    });
}
