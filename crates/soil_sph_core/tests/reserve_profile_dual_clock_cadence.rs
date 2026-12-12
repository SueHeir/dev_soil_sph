use soil_sph_core::free_surface::{
    DueRecord, FreeSurfaceProfileConfig, FreeSurfaceProfiler, ProfileGrid, SnapshotRequest,
};

const DT: f64 = 0.125;

fn profiler(sample_interval_steps: u64, snapshots: Vec<SnapshotRequest>) -> FreeSurfaceProfiler {
    let mut profiler = FreeSurfaceProfiler::default();
    profiler.configure(FreeSurfaceProfileConfig {
        grid: ProfileGrid::new(1.0, 0.5, 2),
        surface_offset: 0.0,
        toe_threshold: 0.01,
        time_ref: 2.0,
        sample_interval_steps,
        initial_snapshot: None,
        snapshots,
        history_capacity: 2,
    });
    profiler
}

#[test]
fn unrecorded_absolute_snapshot_stays_due_across_history_ticks() {
    let request = SnapshotRequest {
        label: "half".into(),
        at: 0.5,
        time_scale: 1.0,
    };
    let mut profiler = profiler(3, vec![request]);
    let expected = [
        None,
        None,
        Some(DueRecord {
            t: 0.375,
            t_norm: 0.1875,
            history: true,
            snapshot: false,
        }),
        Some(DueRecord {
            t: 0.5,
            t_norm: 0.25,
            history: false,
            snapshot: true,
        }),
        Some(DueRecord {
            t: 0.625,
            t_norm: 0.3125,
            history: false,
            snapshot: true,
        }),
        Some(DueRecord {
            t: 0.75,
            t_norm: 0.375,
            history: true,
            snapshot: true,
        }),
    ];

    for (index, due) in expected.into_iter().enumerate() {
        assert_eq!(profiler.tick(DT), due, "step {}", index + 1);
    }
}

#[test]
fn disabled_history_without_snapshots_still_advances_steps() {
    let mut profiler = profiler(0, vec![]);
    assert_eq!(profiler.step(), 0);
    for step in 1..=6 {
        assert_eq!(profiler.tick(DT), None, "step {step}");
        assert_eq!(profiler.step(), step);
    }
    assert!(profiler.history().is_empty());
    assert!(profiler.snapshots().is_empty());
}
