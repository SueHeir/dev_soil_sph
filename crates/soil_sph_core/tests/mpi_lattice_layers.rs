//! Every rank count must insert the same complete lattice, with no layer lost to round-off.

use soil_sph_core::prelude::*;
use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::process::Command;

/// Layers along x (periodic), y (periodic) and z of the frozen floor and of the bed.
const FLOOR: [usize; 3] = [16, 8, 2];
const BED: [usize; 3] = [16, 8, 3];
const SPACING: f64 = 0.00625;

/// Bounds are exact decimals whose differences round to just under a whole layer count.
fn config(ranks: &str) -> String {
    format!(
        r#"
[comm]
processors_x = {ranks}
processors_y = 1
processors_z = 1
[domain]
x_low = -0.5125
x_high = -0.4125
y_low = -0.4625
y_high = -0.4125
z_low = -0.43
z_high = -0.36
boundary_x = "periodic"
boundary_y = "periodic"
boundary_z = "fixed"
[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.02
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
[[sph.insert]]
material = "grain"
region_min = [-0.5125, -0.4625, -0.4125]
region_max = [-0.4125, -0.4125, -0.4]
spacing = {SPACING}
frozen = true
[[sph.insert]]
material = "grain"
region_min = [-0.5125, -0.4625, -0.4]
region_max = [-0.4125, -0.4125, -0.38125]
spacing = {SPACING}
[[run]]
steps = 1
thermo = 1
dt = 1.0e-6
"#
    )
}

fn run_rank(ranks: &str, out: &str) {
    let mut app = App::new();
    app.add_resource(Config::from_str(&config(ranks)));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: Some(out.into()),
    });
    app.add_plugins(CorePlugins).add_plugins(SphDefaultPlugins);
    app.start();
    let atoms = app.get_resource_ref::<Atom>().unwrap();
    let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
    let sph = registry.expect::<SphAtom>("mpi_lattice_layers");
    let rank = app.get_resource_ref::<CommResource>().unwrap().rank();
    let mut text = format!("{}\n", atoms.natoms());
    for i in 0..atoms.nlocal() as usize {
        let cell = |d: usize, min: f64| ((atoms.pos[i][d] - min) / SPACING - 0.5).round() as i64;
        let (x, y, z) = (cell(0, -0.5125), cell(1, -0.4625), cell(2, -0.4125));
        text += &format!("{} {} {x} {y} {z}\n", atoms.tag[i], sph.is_boundary[i]);
    }
    std::fs::write(Path::new(out).join(format!("rank_{rank}.txt")), text).unwrap();
}

/// `tag boundary x y z` of every parcel, merged over the ranks.
fn launch(ranks: usize) -> BTreeSet<String> {
    let out = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!(
        "mpi_lattice_layers_{}_{ranks}",
        std::process::id()
    ));
    std::fs::create_dir_all(&out).unwrap();
    let result = Command::new("mpirun")
        .args(["--oversubscribe", "-np", &ranks.to_string()])
        .arg(std::env::current_exe().unwrap())
        .args(["--rank-run", &ranks.to_string()])
        .arg(&out)
        .output()
        .expect("mpirun must be on PATH");
    assert!(
        result.status.success(),
        "{ranks} ranks failed:\n{}{}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    let expected = FLOOR.iter().product::<usize>() + BED.iter().product::<usize>();
    let mut parcels = BTreeSet::new();
    for rank in 0..ranks {
        let text = std::fs::read_to_string(out.join(format!("rank_{rank}.txt"))).unwrap();
        let mut lines = text.lines();
        let natoms: usize = lines.next().unwrap().parse().unwrap();
        assert_eq!(natoms, expected, "{ranks} ranks: global parcel count");
        for line in lines {
            assert!(parcels.insert(line.to_string()), "{line} owned twice");
        }
    }
    std::fs::remove_dir_all(&out).unwrap();
    assert_eq!(parcels.len(), expected, "{ranks} ranks: owned parcels");
    parcels
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if let [_, flag, ranks, out] = args.as_slice() {
        if flag == "--rank-run" {
            return run_rank(ranks, out);
        }
    }
    let serial = launch(1);
    let cells: BTreeSet<_> = serial
        .iter()
        .map(|line| line.splitn(3, ' ').nth(2).unwrap())
        .collect();
    let layers = FLOOR[2] + BED[2];
    for (x, y, z) in (0..FLOOR[0])
        .flat_map(|x| (0..FLOOR[1]).map(move |y| (x, y)))
        .flat_map(|(x, y)| (0..layers).map(move |z| (x, y, z)))
    {
        assert!(cells.contains(format!("{x} {y} {z}").as_str()), "no parcel in cell {x} {y} {z}");
    }
    for ranks in [2, 4] {
        assert!(launch(ranks) == serial, "{ranks} ranks differ from one rank");
    }
    println!("{} parcels, no empty cell, equal on 1, 2 and 4 ranks", serial.len());
}
