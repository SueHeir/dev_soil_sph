#[path = "../../soil_sph_physics/tests/common/periodic_body.rs"]
mod periodic_body;

use soil_core::comm::{finalize_mpi, get_mpi_world, MpiCommBackend};
use soil_core::CommResource;
use std::process::Command;

const CHILD: &str = "SPH_PERIODIC_TORQUE_CHILD";

fn launch(n: usize) -> Vec<[f64; 6]> {
    let output = Command::new("mpirun")
        .args(["--timeout", "60", "--oversubscribe", "-np", &n.to_string()])
        .arg(std::env::current_exe().unwrap())
        .arg("--nocapture")
        .env(CHILD, "1")
        .output()
        .expect("mpirun must be on PATH");
    let stdout = String::from_utf8(output.stdout).unwrap();
    print!("{stdout}");
    assert!(
        output.status.success(),
        "{n} ranks: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let size = format!("rank-test size={n}");
    assert_eq!(stdout.lines().filter(|line| *line == size).count(), n);
    let loads: Vec<_> = stdout
        .lines()
        .filter_map(|line| line.strip_prefix("loads "))
        .map(|line| {
            line.split_whitespace()
                .map(|s| s.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap()
        })
        .collect();
    assert_eq!(loads.len(), n);
    loads
}

fn main() {
    if std::env::var_os(CHILD).is_some() {
        let comm = CommResource(Box::new(MpiCommBackend::new(get_mpi_world())));
        println!("rank-test size={}", comm.size());
        let ([a, b, c], [x, y, z]) = periodic_body::loads(comm, 0.95, 0.3);
        println!("loads {a} {b} {c} {x} {y} {z}");
        finalize_mpi();
        return;
    }

    let serial = launch(1)[0];
    for n in [2, 4] {
        for loads in launch(n) {
            for d in 0..6 {
                assert!(
                    (loads[d] - serial[d]).abs() <= 1e-12,
                    "{n} ranks: {loads:?} vs {serial:?}"
                );
            }
        }
    }
    for (got, expected) in serial.into_iter().zip([0., 16., 0., 0., 0., 0.5]) {
        assert!(
            (got - expected).abs() <= 1e-12,
            "got {got}, expected {expected}"
        );
    }
}
