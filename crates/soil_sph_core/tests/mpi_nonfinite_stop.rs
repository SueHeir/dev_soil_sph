//! A non-finite state on any rank must stop every rank with the same message, without a deadlock.

use soil_sph_core::prelude::*;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::{Path, PathBuf};
use std::process::{Command, ExitStatus};
use std::time::{Duration, Instant};

const STEPS: usize = 10;
const TIME_LIMIT: Duration = Duration::from_secs(60);
/// Printed by a rank that reaches the time limit.
const DEADLOCK: &str = "rank does not end";

#[derive(Clone, Copy, PartialEq)]
enum Field {
    Density,
    Temperature,
    Force,
    /// Velocity set by a set-up system.
    Velocity,
}
use Field::{Density, Force, Temperature, Velocity};

/// Faults as (rank, field), and the fault that must be named.
struct Case {
    name: &'static str,
    /// Whether only rank `ranks / 2` holds particles.
    sparse: bool,
    /// Whether every ghost gets non-finite rates, which no result may depend on.
    ghosts: bool,
    /// Whether every wall particle gets a non-finite force, which the wall discards.
    walls: bool,
    /// Step of the faults; 0 is the set-up.
    step: usize,
    faults: fn(i32) -> Vec<(i32, Field)>,
    named: Option<usize>,
}

const fn case(name: &'static str, faults: fn(i32) -> Vec<(i32, Field)>) -> Case {
    Case { name, sparse: false, ghosts: false, walls: false, step: 5, faults, named: Some(0) }
}

const CASES: [Case; 14] = [
    // The first case gives the state that the next two must repeat.
    Case { named: None, ..case("clean", |_| vec![]) },
    Case { named: None, ghosts: true, ..case("ghosts", |_| vec![]) },
    Case { named: None, walls: true, ..case("walls", |_| vec![]) },
    case("first_rank", |_| vec![(0, Density)]),
    case("last_rank", |n| vec![(n - 1, Density)]),
    case("last_rank_temperature", |n| vec![(n - 1, Temperature)]),
    case("two_ranks", |n| vec![(n / 2 - 1, Density), (n - 1, Density)]),
    case("two_ranks_temperature", |n| vec![(n / 2 - 1, Temperature), (n - 1, Temperature)]),
    // Density is checked first, so it is named although its rank is higher.
    Case { named: Some(1), ..case("two_fields", |n| vec![(0, Temperature), (n - 1, Density)]) },
    Case { sparse: true, ..case("empty_ranks", |n| vec![(n / 2, Density)]) },
    Case { step: 4, ..case("force", |n| vec![(n - 1, Force)]) },
    Case { step: 5, ..case("force_next_step", |n| vec![(n - 1, Force)]) },
    Case { step: STEPS, ..case("force_last_step", |n| vec![(n / 2 - 1, Force)]) },
    Case { step: 0, ..case("setup", |n| vec![(n - 1, Velocity)]) },
];

/// Fault injection on this rank, and the message expected for each injected fault.
#[derive(Default)]
struct Injection {
    case: String,
    step: usize,
    fault_step: usize,
    ghosts: bool,
    walls: bool,
    fields: Vec<Field>,
    messages: Vec<String>,
}

impl Injection {
    /// Records the message expected for a fault in `quantity` of particle `i`.
    fn expect(&mut self, quantity: &str, atoms: &Atom, i: usize, rank: i32) {
        self.messages.push(format!(
            "non-finite {quantity}: tag={} position={:?} rank={rank}",
            atoms.tag[i], atoms.pos[i]
        ));
    }
}

/// The particle that gets the faults of a rank: a mobile one, as walls are not integrated.
fn target(atoms: &Atom, sph: &SphAtom) -> usize {
    let local = 0..atoms.nlocal() as usize;
    let mobile: Vec<_> = local.filter(|&i| sph.is_boundary[i] <= 0.5).collect();
    mobile[mobile.len() / 2]
}

fn inject(
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    comm: Res<CommResource>,
    mut injection: ResMut<Injection>,
) {
    injection.step += 1;
    let mut sph = registry.expect_mut::<SphAtom>("inject");
    let local = atoms.nlocal() as usize;
    if injection.ghosts {
        assert!(atoms.len() > local, "no ghosts to spoil");
        for i in local..atoms.len() {
            sph.drho_dt[i] = f64::NAN;
            sph.lap_t[i] = f64::INFINITY;
        }
    }
    if injection.step != injection.fault_step {
        return;
    }
    for field in injection.fields.clone() {
        let i = target(&atoms, &sph);
        match field {
            Density => {
                sph.drho_dt[i] = f64::NAN;
                injection.expect("density", &atoms, i, comm.rank());
            }
            Temperature => {
                sph.lap_t[i] = f64::INFINITY;
                injection.expect("granular temperature", &atoms, i, comm.rank());
            }
            Force | Velocity => {}
        }
    }
}

fn inject_force(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    comm: Res<CommResource>,
    mut injection: ResMut<Injection>,
) {
    let sph = registry.expect::<SphAtom>("inject_force");
    if injection.walls {
        let local = 0..atoms.nlocal() as usize;
        for i in local.filter(|&i| sph.is_boundary[i] > 0.5) {
            atoms.force[i] = [f64::NAN; 3];
        }
    }
    if injection.step == injection.fault_step && injection.fields.contains(&Force) {
        let i = target(&atoms, &sph);
        atoms.force[i][1] = f64::NAN;
        injection.expect("velocity", &atoms, i, comm.rank());
    }
}

fn set_up(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    comm: Res<CommResource>,
    mut injection: ResMut<Injection>,
) {
    let case = CASES.iter().find(|c| c.name == injection.case).unwrap();
    let faults = (case.faults)(comm.size());
    injection.fault_step = case.step;
    injection.ghosts = case.ghosts;
    injection.walls = case.walls;
    injection.fields =
        faults.iter().filter(|(rank, _)| *rank == comm.rank()).map(|(_, field)| *field).collect();
    if injection.fields.contains(&Velocity) {
        let i = target(&atoms, &registry.expect::<SphAtom>("set_up"));
        atoms.vel[i][0] = f64::INFINITY;
        injection.expect("velocity", &atoms, i, comm.rank());
    }
}

fn config(ranks: i32, sparse: bool) -> String {
    let (x_min, x_max) = match (sparse, ranks) {
        (false, _) => (0.0, 0.16),
        (true, 2) => (0.08, 0.16),
        (true, _) => (0.08, 0.12),
    };
    format!(
        r#"
[comm]
processors_x = {ranks}
processors_y = 1
processors_z = 1
[domain]
x_low = 0.0
x_high = 0.16
y_low = 0.0
y_high = 0.02
z_low = -0.02
z_high = 0.04
boundary_x = "fixed"
boundary_y = "periodic"
boundary_z = "fixed"
[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.0156
# A particle with a non-finite position has no neighbours after a rebuild.
every = 1
[gravity]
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
region_min = [{x_min}, 0.0, -0.015]
region_max = [{x_max}, 0.02, 0.0]
spacing = 0.005
frozen = true
[[sph.insert]]
material = "glass"
region_min = [{x_min}, 0.0, 0.0]
region_max = [{x_max}, 0.02, 0.02]
spacing = 0.005
initial_temperature = 1.0e-5
[[run]]
steps = {STEPS}
thermo = {STEPS}
dt = 2.5e-5
"#
    )
}

/// Runs one rank; unless `catch`, the stop ends the process as it does for a user.
fn run_rank(ranks: i32, name: &str, catch: bool, out: &Path) {
    std::thread::spawn(|| {
        std::thread::sleep(TIME_LIMIT);
        eprintln!("{DEADLOCK}");
        std::process::exit(124);
    });
    let case = CASES.iter().find(|c| c.name == name).unwrap();
    let mut app = App::new();
    app.add_resource(Config::from_str(&config(ranks, case.sparse)));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: Some(out.to_str().unwrap().into()),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app.add_resource(Injection { case: name.into(), ..Default::default() });
    app.add_setup_system(set_up, ScheduleSetupSet::PostSetup);
    app.add_update_system(
        inject.after("sph_conduction").before("sph_integ_rho"),
        ParticleSimScheduleSet::PreForce,
    );
    app.add_update_system(inject_force.before("sph_freeze"), ParticleSimScheduleSet::PostForce);
    if !catch {
        app.start();
        return;
    }
    let stop = catch_unwind(AssertUnwindSafe(|| app.start())).err();
    let message = stop.map(|payload| *payload.downcast::<String>().unwrap());

    let atoms = app.get_resource_ref::<Atom>().unwrap();
    let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
    let sph = registry.expect::<SphAtom>("mpi_nonfinite_stop");
    let injection = app.get_resource_ref::<Injection>().unwrap();
    let rank = app.get_resource_ref::<CommResource>().unwrap().rank();
    let mut text = format!(
        "{}\n{}\n{}\n",
        message.unwrap_or_default(),
        injection.messages.join(";"),
        injection.step
    );
    for i in 0..atoms.nlocal() as usize {
        text += &format!("{}", atoms.tag[i]);
        let vectors = atoms.pos[i].iter().chain(&atoms.vel[i]).chain(&atoms.force[i]);
        let scalars = [&sph.density[i], &sph.pressure[i], &sph.temperature[i]];
        for value in vectors.chain(&sph.dev_stress[i]).chain(scalars) {
            text += &format!(" {:016x}", value.to_bits());
        }
        text.push('\n');
    }
    std::fs::write(out.join(format!("rank_{rank}.txt")), text).unwrap();
    soil_core::finalize_mpi();
}

/// What one rank recorded.
struct Report {
    message: String,
    injected: Vec<String>,
    steps: usize,
    particles: Vec<String>,
}

/// Exit status, standard error and reports of `case` under `mpirun`.
///
/// `mpirun` itself can hang after its ranks have failed; only then is the case run again.
fn launch(ranks: i32, case: &str, mode: &str) -> (ExitStatus, String, Vec<Report>) {
    for _ in 0..3 {
        if let Some(result) = attempt(ranks, case, mode) {
            return result;
        }
        println!("{case}, {ranks} ranks: mpirun does not end, although no rank hangs");
    }
    panic!("{case}, {ranks} ranks: mpirun does not end");
}

/// One launch; `None` if `mpirun` outlives the time limit of its ranks and had to be killed.
fn attempt(ranks: i32, case: &str, mode: &str) -> Option<(ExitStatus, String, Vec<Report>)> {
    let out = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!(
        "mpi_nonfinite_stop_{}_{ranks}_{case}_{mode}",
        std::process::id()
    ));
    std::fs::create_dir_all(&out).unwrap();
    let log = out.join("stderr.txt");
    let mut child = Command::new("mpirun")
        .args(["--oversubscribe", "-np", &ranks.to_string()])
        .arg(std::env::current_exe().unwrap())
        .args(["--rank-run", &ranks.to_string(), case, mode])
        .arg(&out)
        .stdout(std::fs::File::create(out.join("stdout.txt")).unwrap())
        .stderr(std::fs::File::create(&log).unwrap())
        .spawn()
        .expect("mpirun must be on PATH");
    let start = Instant::now();
    let status = loop {
        if let Some(status) = child.try_wait().unwrap() {
            break Some(status);
        }
        if start.elapsed() > TIME_LIMIT + Duration::from_secs(30) {
            child.kill().unwrap();
            child.wait().unwrap();
            break None;
        }
        std::thread::sleep(Duration::from_millis(20));
    };
    let stderr = String::from_utf8_lossy(&std::fs::read(&log).unwrap()).into_owned();
    assert!(!stderr.contains(DEADLOCK), "{case}, {ranks} ranks: {DEADLOCK}\n{stderr}");
    let reports = (0..ranks).filter_map(|rank| {
        let text = std::fs::read_to_string(out.join(format!("rank_{rank}.txt"))).ok()?;
        let mut lines = text.lines().map(String::from);
        Some(Report {
            message: lines.next()?,
            injected: lines.next()?.split_terminator(';').map(String::from).collect(),
            steps: lines.next()?.parse().ok()?,
            particles: lines.collect(),
        })
    });
    let reports = reports.collect();
    std::fs::remove_dir_all(&out).unwrap();
    status.map(|status| (status, stderr, reports))
}

fn check(case: &Case, ranks: i32, clean: &mut Vec<String>) {
    let name = case.name;
    let (status, stderr, reports) = launch(ranks, name, "catch");
    assert!(status.success(), "{name}, {ranks} ranks: {status}\n{stderr}");
    assert_eq!(reports.len(), ranks as usize, "{name}, {ranks} ranks: a rank did not report");
    for (rank, report) in reports.iter().enumerate() {
        let empty = case.sparse && rank as i32 != ranks / 2;
        assert_eq!(report.particles.is_empty(), empty, "{name}, {ranks} ranks: rank {rank}");
    }
    let Some(named) = case.named else {
        assert!(reports.iter().all(|r| r.message.is_empty() && r.steps == STEPS));
        let mut state: Vec<_> = reports.into_iter().flat_map(|r| r.particles).collect();
        state.sort();
        assert_eq!(state.len(), 32 * 4 * 7, "{name}, {ranks} ranks: particles");
        if clean.is_empty() {
            *clean = state;
        } else {
            assert!(state == *clean, "{name}, {ranks} ranks: state differs from the clean run");
            println!("{name}, {ranks} ranks: {} particles bit-identical", clean.len());
        }
        return;
    };
    let (rank, _) = (case.faults)(ranks)[named];
    let expected = &reports[rank as usize].injected[0];
    for report in &reports {
        assert_eq!(&report.message, expected, "{name}, {ranks} ranks");
        assert_eq!(report.steps, case.step, "{name}, {ranks} ranks: stopped at another step");
    }

    let (status, stderr, _) = launch(ranks, name, "exit");
    assert!(!status.success(), "{name}, {ranks} ranks: the stop must fail the run");
    assert!(stderr.contains(expected.as_str()), "{name}, {ranks} ranks: no message in\n{stderr}");
    let others = stderr.lines().filter(|l| l.contains("non-finite") && !l.contains(expected));
    assert_eq!(others.count(), 0, "{name}, {ranks} ranks: other messages in\n{stderr}");
    println!("{name}, {ranks} ranks: {expected}");
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if let [_, flag, ranks, case, mode, out] = args.as_slice() {
        if flag == "--rank-run" {
            return run_rank(ranks.parse().unwrap(), case, mode == "catch", Path::new(out));
        }
    }
    for ranks in [2, 4] {
        let mut clean = Vec::new();
        for case in &CASES {
            check(case, ranks, &mut clean);
        }
    }
}
