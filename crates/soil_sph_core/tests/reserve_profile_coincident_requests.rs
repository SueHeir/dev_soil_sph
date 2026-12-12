use soil_core::{Atom, CommResource, SingleProcessComm};
use soil_sph_atom::SphAtom;
use soil_sph_core::free_surface::{
    FreeSurfaceProfileConfig, FreeSurfaceProfiler, ProfileGrid, SnapshotRequest,
};

fn profiler(sample_interval_steps: u64) -> FreeSurfaceProfiler {
    let request = |label: &str, at, time_scale| SnapshotRequest {
        label: label.into(),
        at,
        time_scale,
    };
    let mut profiler = FreeSurfaceProfiler::default();
    profiler.configure(FreeSurfaceProfileConfig {
        grid: ProfileGrid::new(1.0, 0.5, 4),
        surface_offset: 0.0,
        toe_threshold: 0.1,
        time_ref: 8.0,
        sample_interval_steps,
        initial_snapshot: None,
        snapshots: vec![
            request("middle", 3.5, 0.5),
            request("last", 0.625, 4.0),
            request("first", 0.625, 2.0),
        ],
        history_capacity: 2,
    });
    profiler
}

fn record_step(p: &mut FreeSurfaceProfiler, history: bool, snapshot: bool) {
    let due = p.tick(1.0).expect("expected a measurement");
    assert_eq!((due.history, due.snapshot), (history, snapshot));
    p.record_due(
        due,
        &Atom::new(),
        &SphAtom::new(),
        &CommResource(Box::new(SingleProcessComm::new())),
    );
}

#[test]
fn coincident_requests_keep_configuration_order_and_sample_times() {
    let mut p = profiler(0);
    assert!(p.tick(1.0).is_none());
    record_step(&mut p, false, true);
    assert_eq!(p.snapshots().label, ["middle", "first"]);
    assert_eq!(p.snapshots().t, [2.0, 2.0]);
    assert_eq!(p.snapshots().t_norm, [0.25, 0.25]);
    assert!(p.history().is_empty());

    record_step(&mut p, false, true);
    assert_eq!(p.snapshots().label, ["middle", "first", "last"]);
    assert_eq!(p.snapshots().t, [2.0, 2.0, 3.0]);
    assert_eq!(p.snapshots().t_norm, [0.25, 0.25, 0.375]);
    assert!(p.history().is_empty());
    assert!(p.tick(1.0).is_none());
}

#[test]
fn snapshot_only_step_preserves_history_and_history_only_step_does_not_recapture() {
    let mut p = profiler(2);
    assert!(p.tick(1.0).is_none());
    record_step(&mut p, true, true);
    assert_eq!(p.history().t, [2.0]);
    assert_eq!(p.snapshots().label, ["middle", "first"]);

    record_step(&mut p, false, true);
    assert_eq!(p.history().t, [2.0]);
    assert_eq!(p.snapshots().label, ["middle", "first", "last"]);

    record_step(&mut p, true, false);
    assert_eq!(p.history().t, [2.0, 4.0]);
    assert_eq!(p.history().t_norm, [0.25, 0.5]);
    assert_eq!(p.snapshots().label, ["middle", "first", "last"]);
    assert_eq!(p.snapshots().t, [2.0, 2.0, 3.0]);
    assert!(p.tick(1.0).is_none());
}
