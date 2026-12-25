//! Slabs narrower than the ghost cutoff must give the one-rank result on 2 and 4 ranks.

use soil_sph_core::prelude::*;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::Command;

/// Per-particle record: neighbour count, then `drho_dt`, density, position, velocity and force.
type State = BTreeMap<u32, (usize, [f64; 11])>;

const PARTICLES: usize = 8 * 6 * 6;
const REL_TOL: f64 = 1e-12;

fn config(ranks: &str, steps: &str) -> String {
    format!(
        r#"
[comm]
processors_x = {ranks}
processors_y = 1
processors_z = 1
[domain]
x_low = 0.0
x_high = 0.04
y_low = 0.0
y_high = 0.03
z_low = 0.0
z_high = 0.03
boundary_x = "fixed"
boundary_y = "fixed"
boundary_z = "fixed"
[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.0156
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
region_min = [0.0, 0.0, 0.0]
region_max = [0.04, 0.03, 0.03]
spacing = 0.005
[[run]]
name = "squeeze"
steps = {steps}
dt = 1.0e-6
"#
    )
}

fn squeeze(mut atoms: ResMut<Atom>) {
    for i in 0..atoms.nlocal() as usize {
        let x = atoms.pos[i][0];
        atoms.vel[i] = [-10.0 * x, 0.0, 0.0];
    }
}

fn run_rank(ranks: &str, steps: &str, out: &str) {
    let mut app = App::new();
    app.add_resource(Config::from_str(&config(ranks, steps)));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: Some(out.into()),
    });
    app.add_plugins(CorePlugins).add_plugins(SphDefaultPlugins);
    app.add_setup_system(squeeze, ScheduleSetupSet::PostSetup);
    app.start();

    let atoms = app.get_resource_ref::<Atom>().unwrap();
    let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
    let sph = registry.expect::<SphAtom>("mpi_narrow_ranks");
    let neighbor = app.get_resource_ref::<Neighbor>().unwrap();
    let rank = app.get_resource_ref::<CommResource>().unwrap().rank();
    let nlocal = atoms.nlocal() as usize;
    let mut counts = vec![0usize; nlocal];
    for (i, _) in neighbor.pairs(nlocal) {
        counts[i] += 1;
    }
    let mut text = String::new();
    for i in 0..nlocal {
        text += &format!("{} {}", atoms.tag[i], counts[i]);
        let scalars = [sph.drho_dt[i], sph.density[i]];
        let vectors = atoms.pos[i]
            .iter()
            .chain(&atoms.vel[i])
            .chain(&atoms.force[i]);
        for value in scalars.iter().chain(vectors) {
            text += &format!(" {value:e}");
        }
        text.push('\n');
    }
    std::fs::write(Path::new(out).join(format!("rank_{rank}.txt")), text).unwrap();
}

fn launch(ranks: usize, steps: usize) -> State {
    let out = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!(
        "mpi_narrow_ranks_{}_{ranks}_{steps}",
        std::process::id()
    ));
    std::fs::create_dir_all(&out).unwrap();
    let result = Command::new("mpirun")
        .args(["--oversubscribe", "-np", &ranks.to_string()])
        .arg(std::env::current_exe().unwrap())
        .args(["--rank-run", &ranks.to_string(), &steps.to_string()])
        .arg(&out)
        .output()
        .expect("mpirun must be on PATH");
    assert!(
        result.status.success(),
        "{ranks} ranks failed:\n{}{}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    let mut state = State::new();
    for rank in 0..ranks {
        let text = std::fs::read_to_string(out.join(format!("rank_{rank}.txt"))).unwrap();
        for line in text.lines() {
            let mut fields = line.split(' ');
            let tag = fields.next().unwrap().parse().unwrap();
            let count = fields.next().unwrap().parse().unwrap();
            let values: Vec<f64> = fields.map(|x| x.parse().unwrap()).collect();
            let previous = state.insert(tag, (count, values.try_into().unwrap()));
            assert!(
                previous.is_none(),
                "{ranks} ranks: tag {tag} is owned twice"
            );
        }
    }
    std::fs::remove_dir_all(&out).unwrap();
    assert_eq!(state.len(), PARTICLES, "{ranks} ranks: particle count");
    state
}

fn mismatches(serial: &State, parallel: &State) -> Vec<String> {
    let mut scale = [0.0f64; 11];
    for (_, values) in serial.values() {
        for (s, v) in scale.iter_mut().zip(values) {
            *s = s.max(v.abs());
        }
    }
    let mut out = Vec::new();
    for (tag, (count, values)) in serial {
        let (other_count, other) = &parallel[tag];
        let close = (0..11).all(|k| (values[k] - other[k]).abs() <= REL_TOL * scale[k]);
        if count != other_count || !close {
            out.push(format!(
                "tag {tag}: neighbours {count} vs {other_count}, drho_dt {:.2} vs {:.2}",
                values[0], other[0]
            ));
        }
    }
    out
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if let [_, flag, ranks, steps, out] = args.as_slice() {
        if flag == "--rank-run" {
            return run_rank(ranks, steps, out);
        }
    }
    let mut failed = false;
    for steps in [1, 200] {
        let serial = launch(1, steps);
        for ranks in [2, 4] {
            let bad = mismatches(&serial, &launch(ranks, steps));
            println!(
                "{steps} steps, {ranks} ranks: {} of {PARTICLES} particles differ",
                bad.len()
            );
            for line in bad.iter().take(5) {
                println!("  {line}");
            }
            failed |= !bad.is_empty();
        }
    }
    assert!(!failed, "results depend on the rank count");
}
