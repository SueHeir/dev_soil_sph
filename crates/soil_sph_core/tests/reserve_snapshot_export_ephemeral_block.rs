use soil_core::{Atom, CommResource, SingleProcessComm};
use soil_sph_atom::SphAtom;
use soil_sph_core::free_surface::{FreeSurfaceProfileConfig, FreeSurfaceProfiler, ProfileGrid};

fn initial_profiler() -> FreeSurfaceProfiler {
    let mut profiler = FreeSurfaceProfiler::default();
    profiler.configure(FreeSurfaceProfileConfig {
        grid: ProfileGrid::new(2.0, 1.0, 4),
        surface_offset: 0.0,
        toe_threshold: 0.1,
        time_ref: 2.0,
        sample_interval_steps: 1,
        initial_snapshot: Some("initial".into()),
        snapshots: vec![],
        history_capacity: 1,
    });
    profiler.capture_initial(
        &Atom::default(),
        &SphAtom::default(),
        &CommResource(Box::new(SingleProcessComm::new())),
    );
    profiler
}

type Row<'a> = (&'a str, f64, f64, f64, f64);

fn rows(csv: &str) -> Vec<Row<'_>> {
    let mut lines = csv.lines();
    assert_eq!(lines.next(), Some("label,t,t_over_tref,x,h"));
    lines
        .map(|line| {
            let [label, t, normalized, x, h]: [&str; 5] =
                line.split(',').collect::<Vec<_>>().try_into().unwrap();
            (
                label,
                t.parse().unwrap(),
                normalized.parse().unwrap(),
                x.parse().unwrap(),
                h.parse().unwrap(),
            )
        })
        .collect()
}

const INITIAL: [Row<'static>; 4] = [
    ("initial", 0.0, 0.0, -1.5, 0.0),
    ("initial", 0.0, 0.0, -0.5, 0.0),
    ("initial", 0.0, 0.0, 0.5, 0.0),
    ("initial", 0.0, 0.0, 1.5, 0.0),
];

#[test]
fn extra_block_follows_initial_in_bin_order() {
    let profiler = initial_profiler();
    let csv = profiler.snapshots_csv(Some(("crest", 3.5, 1.25, &[0.75, 2.5, 0.125, 1.0])));
    let parsed = rows(&csv);
    assert_eq!(&parsed[..4], INITIAL);
    assert_eq!(
        &parsed[4..],
        [
            ("crest", 3.5, 1.25, -1.5, 0.75),
            ("crest", 3.5, 1.25, -0.5, 2.5),
            ("crest", 3.5, 1.25, 0.5, 0.125),
            ("crest", 3.5, 1.25, 1.5, 1.0),
        ]
    );
}

#[test]
fn successive_extras_leave_stored_snapshots_unchanged() {
    let profiler = initial_profiler();
    let baseline = profiler.snapshots_csv(None);
    let count = profiler.snapshots().len();
    assert_eq!(count, 1);
    assert_eq!(rows(&baseline), INITIAL);

    let first = profiler.snapshots_csv(Some(("crest", 3.5, 1.25, &[0.75, 2.5, 0.125, 1.0])));
    assert_eq!(rows(&first).len(), 8);
    assert_eq!(profiler.snapshots().len(), count);
    assert_eq!(profiler.snapshots_csv(None), baseline);

    let second = profiler.snapshots_csv(Some(("late", 7.25, 4.5, &[3.0, 0.25, 1.5, 0.625])));
    let parsed = rows(&second);
    assert_eq!(&parsed[..4], INITIAL);
    assert_eq!(
        &parsed[4..],
        [
            ("late", 7.25, 4.5, -1.5, 3.0),
            ("late", 7.25, 4.5, -0.5, 0.25),
            ("late", 7.25, 4.5, 0.5, 1.5),
            ("late", 7.25, 4.5, 1.5, 0.625),
        ]
    );
    assert_eq!(profiler.snapshots().len(), count);
    assert_eq!(profiler.snapshots_csv(None), baseline);
}
