use grass_app::prelude::*;
use soil_core::comm::{finalize_mpi, get_mpi_world, MpiCommBackend};
use soil_core::{Atom, AtomDataRegistry, CommResource, ParticleSimScheduleSet, ParticleStore};
use soil_sph_atom::SphAtom;
use soil_sph_physics::{sph_freeze_boundary, SphPlateForce};
use std::process::Command;

const CHILD: &str = "SPH_PLATE_FORCE_CHILD";

fn run_rank(comm: CommResource) {
    let rank = comm.rank();
    let size = comm.size();
    println!("rank-test size={size}");
    let mut app = App::new();
    app.add_resource(comm);
    app.add_resource(Atom::new());
    app.add_resource(AtomDataRegistry::new());
    app.add_resource(SphPlateForce::default());
    soil_core::register_atom_data!(&mut app, SphAtom::new());
    app.add_update_system(sph_freeze_boundary, ParticleSimScheduleSet::PostForce);
    app.organize_systems();

    // Nothing is driven in the third step, which must keep the last values.
    for step in 1..=3 {
        {
            let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
            let cell = app.resource_cell(std::any::TypeId::of::<Atom>()).unwrap();
            let mut resource = cell.borrow_mut();
            let atoms = resource.downcast_mut::<Atom>().unwrap();
            // One particle moves from rank 0 to rank 1; ranks 2 and 3 stay empty.
            let owned = match (size, rank, step) {
                (.., 3) => 0,
                (1, ..) => 3,
                (_, 0, 1) => 1,
                (_, 1, 1) => 2,
                (_, 1, 2) => 3,
                _ => 0,
            };
            while (atoms.nlocal() as usize) < owned {
                ParticleStore::new(atoms, &registry)
                    .push_default_local(3)
                    .unwrap();
            }
            let mut sph = registry.expect_mut::<SphAtom>("plate force");
            for i in 0..atoms.nlocal() as usize {
                sph.is_boundary[i] = 1.0;
                sph.boundary_vel[i] = if i < owned { [0., 0., -1.] } else { [0.; 3] };
                let x = (i + 1 + usize::from(owned == 2)) as f64;
                atoms.pos[i][2] = x * x - step as f64;
                atoms.force[i] = [x, -x, step as f64 * x];
            }
        }
        app.run();
        let plate = app.get_resource_ref::<SphPlateForce>().unwrap();
        println!(
            "plate {rank} {step} {:?} {} {}",
            plate.force, plate.z, plate.n
        );
    }
}

fn launch(n: usize) -> String {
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
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let size = format!("rank-test size={n}");
    assert_eq!(stdout.lines().filter(|line| *line == size).count(), n);
    stdout
}

fn main() {
    if std::env::var_os(CHILD).is_some() {
        run_rank(CommResource(Box::new(MpiCommBackend::new(get_mpi_world()))));
        finalize_mpi();
        return;
    }
    let results = [1, 2, 4].map(|n| (n, launch(n)));
    for (n, stdout) in results {
        for rank in 0..n {
            for (step, force, z) in [(1, 6., 11. / 3.), (2, 12., 8. / 3.), (3, 12., 8. / 3.)] {
                let expected = format!("plate {rank} {step} [6.0, -6.0, {force:?}] {z} 3");
                assert!(
                    stdout.lines().any(|line| line == expected),
                    "{n} ranks: expected {expected}"
                );
            }
        }
    }
}
