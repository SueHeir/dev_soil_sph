use soil_core::{Atom, CommResource, SingleProcessComm};
use soil_sph_atom::SphAtom;
use soil_sph_core::free_surface::{
    FreeSurfaceProfileConfig, FreeSurfaceProfiler, ProfileGrid, SnapshotRequest,
};

fn config(nbins: usize, initial: Option<&str>) -> FreeSurfaceProfileConfig {
    FreeSurfaceProfileConfig {
        grid: ProfileGrid::new(1.0, 2.0 / nbins as f64, nbins),
        surface_offset: 0.0,
        toe_threshold: 0.1,
        time_ref: 2.0,
        sample_interval_steps: 2,
        initial_snapshot: initial.map(str::to_owned),
        snapshots: vec![SnapshotRequest {
            label: "scheduled".into(),
            at: 0.5,
            time_scale: 1.0,
        }],
        history_capacity: 4,
    }
}

fn completed_run() -> (FreeSurfaceProfiler, Atom, SphAtom, CommResource) {
    let mut atoms = Atom::default();
    atoms.dt = 0.25;
    let sph = SphAtom::default();
    let comm = CommResource(Box::new(SingleProcessComm::default()));
    let mut profiler = FreeSurfaceProfiler::default();
    profiler.configure(config(4, Some("initial")));
    profiler.capture_initial(&atoms, &sph, &comm);
    profiler.advance(&atoms, &sph, &comm);
    profiler.advance(&atoms, &sph, &comm);

    assert_eq!(profiler.step(), 2);
    assert_eq!(profiler.history().t, [0.0, 0.5]);
    let snapshots = profiler.snapshots();
    assert_eq!(snapshots.label, ["initial", "scheduled"]);
    assert_eq!(snapshots.t, [0.0, 0.5]);
    assert_eq!(snapshots.profile(1), &[0.0; 4]);
    (profiler, atoms, sph, comm)
}

fn assert_no_snapshots(profiler: &FreeSurfaceProfiler) {
    let snapshots = profiler.snapshots();
    assert!(snapshots.label.is_empty());
    assert!(snapshots.t.is_empty());
    assert!(snapshots.t_norm.is_empty());
    assert!(snapshots.heights.is_empty());
}

#[test]
fn reconfigure_clears_recorded_data_and_resizes_scratch() {
    let (mut profiler, ..) = completed_run();
    profiler.configure(config(8, None));

    assert_eq!(profiler.step(), 0);
    assert_eq!(profiler.last_profile(), &[0.0; 8]);
    let history = profiler.history();
    assert!(history.t.is_empty());
    assert!(history.t_norm.is_empty());
    assert!(history.x_front.is_empty());
    assert!(history.front_reach.is_empty());
    assert!(history.h_center.is_empty());
    assert!(history.h_max.is_empty());
    assert!(history.max_speed.is_empty());
    assert!(history.kinetic_energy.is_empty());
    assert_no_snapshots(&profiler);
}

#[test]
fn restart_records_only_initial_history_then_replays_request_at_new_width() {
    let (mut profiler, atoms, sph, comm) = completed_run();
    profiler.configure(config(2, None));
    profiler.capture_initial(&atoms, &sph, &comm);

    assert_eq!(profiler.step(), 0);
    assert_eq!(profiler.history().t, [0.0]);
    assert_eq!(profiler.history().t_norm, [0.0]);
    assert_no_snapshots(&profiler);

    profiler.advance(&atoms, &sph, &comm);
    assert_no_snapshots(&profiler);
    profiler.advance(&atoms, &sph, &comm);
    assert_eq!(profiler.step(), 2);
    let snapshots = profiler.snapshots();
    assert_eq!(snapshots.label, ["scheduled"]);
    assert_eq!(snapshots.t, [0.5]);
    assert_eq!(snapshots.t_norm, [0.25]);
    assert_eq!(snapshots.heights, [0.0; 2]);
    assert_eq!(snapshots.profile(0), &[0.0; 2]);

    profiler.advance(&atoms, &sph, &comm);
    assert_eq!(profiler.snapshots().len(), 1);
}
