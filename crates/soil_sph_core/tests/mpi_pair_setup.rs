//! A mixed pair split across ranks must stop even ranks with no particles.

use soil_sph_core::prelude::*;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::process::Command;

const CHILD: &str = "SPH_PAIR_CASE";

fn config(size: i32, case: &str) -> String {
    let mut cfg = format!(
        r#"
[comm]
processors_x = {size}
processors_y = 1
processors_z = 1
[domain]
x_low = 0.0
x_high = 0.8
y_low = 0.0
y_high = 0.2
z_low = 0.0
z_high = 0.2
boundary_x = "fixed"
boundary_y = "fixed"
boundary_z = "fixed"
[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.04
[[sph.materials]]
name = "grain"
mu_s = 0.38
mu_2 = 0.64
i0 = 0.28
rho_s = 2500.0
rho_c = 1500.0
bulk_modulus = 3.75e6
poisson = 0.3
d = 0.5e-3
[[sph.fluids]]
name = "water"
rho_0 = 1000.0
c_0 = 20.0
mu = 0.001
[[run]]
steps = 1
thermo = 1
dt = 1.0e-6
"#
    );
    for (side, x) in [("first", 0.09), ("last", 0.69)] {
        let fault = case.ends_with(side);
        let material = if fault && case.starts_with("fluid") {
            "water"
        } else {
            "grain"
        };
        let h = if fault && case.starts_with('h') {
            2.6
        } else {
            1.3
        };
        cfg += &format!(
            r#"
[[sph.insert]]
material = "{material}"
region_min = [{x}, 0.09, 0.09]
region_max = [{end}, 0.10, 0.10]
spacing = 0.01
h_factor = {h}
"#,
            end = x + 0.01
        );
    }
    cfg
}

fn report_size(comm: Res<CommResource>) {
    println!("rank-test size={}", comm.size());
}

fn run_rank(size: i32, case: &str) {
    let mut app = App::new();
    app.add_resource(Config::from_str(&config(size, case)));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: Some(env!("CARGO_TARGET_TMPDIR").into()),
    });
    app.add_plugins(CorePlugins).add_plugins(SphDefaultPlugins);
    app.add_setup_system(report_size, ScheduleSetupSet::Setup);
    let result = catch_unwind(AssertUnwindSafe(|| app.start()));
    let rank = app.get_resource_ref::<CommResource>().unwrap().rank();
    let atoms = app.get_resource_ref::<Atom>().unwrap();
    let expected = usize::from(rank == 0) + usize::from(rank == size - 1);
    assert_eq!(atoms.nlocal() as usize, expected);
    let outcome = match result {
        Ok(_) => "completed".to_owned(),
        Err(payload) => payload
            .downcast_ref::<String>()
            .cloned()
            .unwrap_or_else(|| payload.downcast_ref::<&str>().unwrap().to_string()),
    };
    println!("rank={rank} outcome={outcome}");
    soil_core::finalize_mpi();
}

fn main() {
    if let Ok(case) = std::env::var(CHILD) {
        return run_rank(
            std::env::var("SPH_PAIR_SIZE").unwrap().parse().unwrap(),
            &case,
        );
    }
    let mut failures = Vec::new();
    for size in [1, 2, 4] {
        for (case, expected) in [
            ("uniform", "completed"),
            ("h-first", "mixed smoothing lengths"),
            ("h-last", "mixed smoothing lengths"),
            ("fluid-first", "mixed material models"),
            ("fluid-last", "mixed material models"),
        ] {
            if size == 1 && case != "uniform" {
                continue;
            }
            let output = Command::new("mpirun")
                .args([
                    "--timeout",
                    "60",
                    "--oversubscribe",
                    "-np",
                    &size.to_string(),
                ])
                .arg(std::env::current_exe().unwrap())
                .arg("--nocapture")
                .env(CHILD, case)
                .env("SPH_PAIR_SIZE", size.to_string())
                .output()
                .expect("mpirun must be on PATH");
            let stdout = String::from_utf8_lossy(&output.stdout);
            let stderr = String::from_utf8_lossy(&output.stderr);
            assert!(output.status.success(), "{case}: {stdout}\n{stderr}");
            let sizes: Vec<_> = stdout
                .lines()
                .filter(|s| s.starts_with("rank-test size="))
                .collect();
            assert_eq!(
                sizes,
                vec![format!("rank-test size={size}"); size],
                "{stdout}"
            );
            println!("{case}");
            for line in sizes {
                println!("{line}");
            }
            for rank in 0..size {
                let prefix = format!("rank={rank} outcome=");
                let got = stdout
                    .lines()
                    .find_map(|line| line.strip_prefix(&prefix))
                    .unwrap();
                if !got.contains(expected) {
                    failures.push(format!(
                        "{size} ranks {case} rank {rank}: got {got}, expected {expected}"
                    ));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
