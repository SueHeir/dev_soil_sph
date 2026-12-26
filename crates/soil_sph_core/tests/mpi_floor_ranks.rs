//! Resting, flowing and rank-crossing beds must give the one-rank result on 2 and 4 ranks.

use soil_sph_core::prelude::*;
use std::collections::{BTreeMap, HashSet};
use std::path::{Path, PathBuf};
use std::process::Command;

/// Per-particle density, position, velocity, force and deviatoric stress.
type State = BTreeMap<u32, Vec<f64>>;

const STEPS: usize = 300;
const REL_TOL: f64 = 1e-9;

/// Name, slope, floor option and launch speed of a bed.
struct Case {
    name: &'static str,
    slope: f64,
    floor: &'static str,
    launch: f64,
}

const CASES: [Case; 4] = [
    case("flat", 0.0, "", 0.0),
    case("rough", 0.40, "", 0.0),
    case("smooth", 0.30, "wall_friction = 0.25", 0.0),
    // 7.5 mm of travel carries whole parcel columns across every rank border.
    case("crossing", 0.0, "", 1.0),
];

const fn case(name: &'static str, slope: f64, floor: &'static str, launch: f64) -> Case {
    Case {
        name,
        slope,
        floor,
        launch,
    }
}

/// Parcels that arrived from another rank since the start of the run.
#[derive(Default)]
struct Arrivals {
    owned: HashSet<u32>,
    count: usize,
}

fn count_arrivals(atoms: Res<Atom>, mut arrivals: ResMut<Arrivals>) {
    let owned: HashSet<u32> = atoms.tag[..atoms.nlocal() as usize].iter().copied().collect();
    if !arrivals.owned.is_empty() {
        arrivals.count += owned.difference(&arrivals.owned).count();
    }
    arrivals.owned = owned;
}

fn config(ranks: &str, case: &Case) -> String {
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
{floor}
[[sph.insert]]
material = "glass"
region_min = [0.0, 0.0, 0.0]
region_max = [0.08, 0.02, 0.02]
spacing = 0.005
initial_temperature = 1.0e-5
velocity = [{launch:?}, 0.0, 0.0]
[[run]]
steps = {STEPS}
thermo = {STEPS}
dt = 2.5e-5
"#,
        gx = 9.81 * case.slope,
        floor = case.floor,
        launch = case.launch,
    )
}

fn run_rank(ranks: &str, name: &str, out: &str) {
    let case = CASES.iter().find(|c| c.name == name).unwrap();
    let mut app = App::new();
    app.add_resource(Config::from_str(&config(ranks, case)));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: Some(out.into()),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app.add_resource(Arrivals::default());
    app.add_update_system(count_arrivals, ParticleSimScheduleSet::PostForce);
    app.start();

    let atoms = app.get_resource_ref::<Atom>().unwrap();
    let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
    let sph = registry.expect::<SphAtom>("mpi_floor_ranks");
    let rank = app.get_resource_ref::<CommResource>().unwrap().rank();
    let mut text = format!("{}\n", app.get_resource_ref::<Arrivals>().unwrap().count);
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

/// Final state and number of rank changes of `case` on `ranks` ranks.
fn launch(ranks: usize, case: &str) -> (State, usize) {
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
    let mut arrivals = 0;
    for rank in 0..ranks {
        let text = std::fs::read_to_string(out.join(format!("rank_{rank}.txt"))).unwrap();
        let mut lines = text.lines();
        arrivals += lines.next().unwrap().parse::<usize>().unwrap();
        for line in lines {
            let mut fields = line.split(' ');
            let tag = fields.next().unwrap().parse().unwrap();
            let values = fields.map(|x| x.parse().unwrap()).collect();
            assert!(state.insert(tag, values).is_none(), "tag {tag} twice");
        }
    }
    std::fs::remove_dir_all(&out).unwrap();
    assert_eq!(state.len(), 16 * 4 * 7, "{case}, {ranks} ranks: particles");
    (state, arrivals)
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
    for case in &CASES {
        let name = case.name;
        let (serial, _) = launch(1, name);
        let speed = serial.values().fold(0.0f64, |m, v| m.max(v[4]));
        let still = case.slope == 0.0 && case.launch == 0.0;
        assert!(still || speed > 1.0e-3, "{name}: the bed did not move");
        for ranks in [2, 4] {
            let (state, arrivals) = launch(ranks, name);
            let worst = worst_difference(&serial, &state);
            println!(
                "{name}, {ranks} ranks: largest relative difference {worst:.1e}, \
                 {arrivals} rank changes"
            );
            assert!(
                case.launch == 0.0 || arrivals >= 16 * ranks,
                "{name}: only {arrivals} parcels changed rank"
            );
            failed |= worst > REL_TOL;
        }
    }
    assert!(!failed, "results depend on the rank count");
}
