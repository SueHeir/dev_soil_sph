//! Insertion must print its warnings about gaps and overlaps, and refuse unusable blocks.

use grass_app::prelude::*;
use soil_core::{Atom, AtomDataRegistry, Domain, ParticleSimScheduleSet};
use soil_sph_atom::{sph_insert_atoms, SphAtom, SphConfig, SphInsertConfig, SphMaterialTable};
use soil_sph_constitutive::MaterialParams;
use std::process::{Command, Output, Stdio};
use std::time::{Duration, Instant};

const CASE: &str = "INSERT_WARNINGS_CASE";

/// Inserts a lattice, `length` long, in a domain with a periodic y axis of 20 mm.
fn insert(length: f64, spacing: f64) -> App {
    let mut app = App::new();
    let mut domain = Domain::new();
    domain.boundaries_high = [0.02; 3];
    domain.sub_domain_high = [0.02; 3];
    domain.update_derived();
    app.add_resource(domain);
    app.add_resource(Atom::new());
    app.add_resource(AtomDataRegistry::new());
    soil_core::register_atom_data!(&mut app, SphAtom::new());
    let mut table = SphMaterialTable::new();
    table.add("glass", MaterialParams::glass_beads_v0());
    app.add_resource(table);
    app.add_resource(SphConfig {
        insert: Some(vec![SphInsertConfig {
            material: "glass".into(),
            region_min: [0.0; 3],
            region_max: [0.02, length, 0.02],
            spacing,
            velocity: None,
            rest_density: None,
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

/// Runs in a child process, where standard error can be captured.
#[test]
fn child() {
    if let Ok(case) = std::env::var(CASE) {
        let (length, spacing) = case.split_once(' ').unwrap();
        let app = insert(length.parse().unwrap(), spacing.parse().unwrap());
        assert!(app.get_resource_ref::<Atom>().unwrap().nlocal() > 0);
    }
}

/// Output of the child, which is killed if it takes longer than 30 s.
fn run_child(length: f64, spacing: f64) -> Output {
    let mut child = Command::new(std::env::current_exe().unwrap())
        .args(["--exact", "child", "--nocapture"])
        .env(CASE, format!("{length} {spacing}"))
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let start = Instant::now();
    while child.try_wait().unwrap().is_none() {
        if start.elapsed() > Duration::from_secs(30) {
            child.kill().unwrap();
            child.wait().unwrap();
            panic!("length {length}, spacing {spacing}: insertion does not end");
        }
        std::thread::sleep(Duration::from_millis(5));
    }
    child.wait_with_output().unwrap()
}

fn warnings(length: f64) -> Vec<String> {
    let output = run_child(length, 0.005);
    let stderr = String::from_utf8(output.stderr).unwrap();
    assert!(output.status.success(), "{stderr}");
    stderr.lines().filter(|line| line.starts_with("WARNING")).map(String::from).collect()
}

#[test]
fn non_finite_blocks_are_refused() {
    for (length, spacing) in [(f64::NAN, 0.005), (f64::INFINITY, 0.005), (0.02, f64::NAN)] {
        let output = run_child(length, spacing);
        let stderr = String::from_utf8(output.stderr).unwrap();
        assert_eq!(output.status.code(), Some(1), "length {length}, spacing {spacing}: {stderr}");
        assert!(stderr.contains("ERROR: region_min, region_max and spacing"), "{stderr}");
    }
}

#[test]
fn insertion_prints_its_warnings() {
    for (length, expected) in [
        (0.015, "5.00e-3 m apart along periodic y"),
        (0.018, "3.60 layers long along y"),
        (0.025, "5.00e-3 m longer than the periodic y axis"),
    ] {
        let found = warnings(length);
        assert_eq!(found.len(), 1, "length {length}: {found:?}");
        assert!(found[0].contains(expected), "length {length}: {found:?}");
    }
    assert!(warnings(0.02).is_empty());
}
