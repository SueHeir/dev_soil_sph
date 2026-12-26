//! Flat and tilted beds on rough and smooth floors must give the one-rank result on 2 and 4 ranks.

use soil_sph_core::prelude::*;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::Command;

/// Per-particle density, position, velocity, force and deviatoric stress.
type State = BTreeMap<u32, Vec<f64>>;

const STEPS: usize = 300;
const REL_TOL: f64 = 1e-9;
const CASES: [(&str, f64, &str); 3] = [
    ("flat", 0.0, ""),
    ("rough", 0.40, ""),
    ("smooth", 0.30, "wall_friction = 0.25"),
];

fn config(ranks: &str, slope: f64, wall: &str) -> String {
    format!(
        r#"
[comm]
processors_x = {ranks}
processors_y = 1
processors_z = 1
[domain]
x_low = 0.0
x_high = 0.08
y_low = 0.0
y_high = 0.02
z_low = -0.02
z_high = 0.04
boundary_x = "periodic"
boundary_y = "periodic"
boundary_z = "fixed"
[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.0156
[gravity]
gx = {gx}
gz = -9.81
[[sph.materials]]
name = "glass"
mu_s = 0.38
mu_2 = 0.64
i0 = 0.28
rho_s = 2500.0
rho_c = 1500.0
bulk_modulus = 3.75e6
poisson = 0.3
d = 0.5e-3
[[sph.insert]]
material = "glass"
region_min = [0.0, 0.0, -0.015]
region_max = [0.08, 0.02, 0.0]
spacing = 0.005
frozen = true
{wall}
[[sph.insert]]
material = "glass"
region_min = [0.0, 0.0, 0.0]
region_max = [0.08, 0.02, 0.02]
spacing = 0.005
initial_temperature = 1.0e-5
[[run]]
steps = {STEPS}
thermo = {STEPS}
dt = 2.5e-5
"#,
        gx = 9.81 * slope
    )
}

fn run_rank(ranks: &str, case: &str, out: &str) {
    let (_, slope, wall) = CASES.iter().find(|c| c.0 == case).unwrap();
    let mut app = App::new();
    app.add_resource(Config::from_str(&config(ranks, *slope, wall)));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: Some(out.into()),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app.start();

    let atoms = app.get_resource_ref::<Atom>().unwrap();
    let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
    let sph = registry.expect::<SphAtom>("mpi_floor_ranks");
    let rank = app.get_resource_ref::<CommResource>().unwrap().rank();
    let mut text = String::new();
    for i in 0..atoms.nlocal() as usize {
        text += &format!("{} {:e}", atoms.tag[i], sph.density[i]);
        let vectors = atoms.pos[i]
            .iter()
            .chain(&atoms.vel[i])
            .chain(&atoms.force[i]);
        for value in vectors.chain(&sph.dev_stress[i]) {
            text += &format!(" {value:e}");
        }
        text.push('\n');
    }
    std::fs::write(Path::new(out).join(format!("rank_{rank}.txt")), text).unwrap();
}

fn launch(ranks: usize, case: &str) -> State {
    let out = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!(
        "mpi_floor_ranks_{}_{ranks}_{case}",
        std::process::id()
    ));
    std::fs::create_dir_all(&out).unwrap();
    let result = Command::new("mpirun")
        .args(["--oversubscribe", "-np", &ranks.to_string()])
        .arg(std::env::current_exe().unwrap())
        .args(["--rank-run", &ranks.to_string(), case])
        .arg(&out)
        .output()
        .expect("mpirun must be on PATH");
    assert!(
        result.status.success(),
        "{case}, {ranks} ranks failed:\n{}{}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    let mut state = State::new();
    for rank in 0..ranks {
        let text = std::fs::read_to_string(out.join(format!("rank_{rank}.txt"))).unwrap();
        for line in text.lines() {
            let mut fields = line.split(' ');
            let tag = fields.next().unwrap().parse().unwrap();
            let values = fields.map(|x| x.parse().unwrap()).collect();
            assert!(state.insert(tag, values).is_none(), "tag {tag} twice");
        }
    }
    std::fs::remove_dir_all(&out).unwrap();
    assert_eq!(state.len(), 16 * 4 * 7, "{case}, {ranks} ranks: particles");
    state
}

/// Largest difference of any field, relative to the largest value of that kind of field.
fn worst_difference(serial: &State, parallel: &State) -> f64 {
    const GROUPS: [std::ops::Range<usize>; 5] = [0..1, 1..4, 4..7, 7..10, 10..16];
    let mut worst = 0.0f64;
    for group in GROUPS {
        let values = serial.values().flat_map(|v| &v[group.clone()]);
        let scale = values.fold(1e-300f64, |m, x| m.max(x.abs()));
        for (tag, a) in serial {
            for k in group.clone() {
                worst = worst.max((a[k] - parallel[tag][k]).abs() / scale);
            }
        }
    }
    worst
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if let [_, flag, ranks, case, out] = args.as_slice() {
        if flag == "--rank-run" {
            return run_rank(ranks, case, out);
        }
    }
    let mut failed = false;
    for (case, slope, _) in CASES {
        let serial = launch(1, case);
        let speed = serial.values().fold(0.0f64, |m, v| m.max(v[4]));
        assert!(slope == 0.0 || speed > 1.0e-3, "{case}: the bed did not move");
        for ranks in [2, 4] {
            let worst = worst_difference(&serial, &launch(ranks, case));
            println!("{case}, {ranks} ranks: largest relative difference {worst:.1e}");
            failed |= worst > REL_TOL;
        }
    }
    assert!(!failed, "results depend on the rank count");
}
