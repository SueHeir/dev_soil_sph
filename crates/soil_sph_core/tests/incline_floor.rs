//! A thin bed must stay at rest on a frozen floor below `tan θ = μ_s` and flow above it.

#![cfg(not(feature = "mpi_backend"))]

use soil_sph_core::prelude::*;
use std::any::TypeId;

const MU_S: f64 = 0.38;
const G: f64 = 9.81;
const DX: f64 = 0.005;
const WIDTH: usize = 4;
const DT: f64 = 2.5e-5;
const PHASE_STEPS: usize = 800;

/// Velocity factor per step and the floor force summed over the measured steps.
struct Bench {
    keep: f64,
    floor: [f64; 3],
}

/// Bed state after the free phase.
struct Outcome {
    slip: f64,
    mean: f64,
    traction_ratio: f64,
}

fn floor_force(atoms: Res<Atom>, registry: Res<AtomDataRegistry>, mut bench: ResMut<Bench>) {
    let sph = registry.expect::<SphAtom>("floor_force");
    for i in 0..atoms.nlocal() as usize {
        if sph.is_boundary[i] > 0.5 {
            for d in 0..3 {
                bench.floor[d] += atoms.force[i][d];
            }
        }
    }
}

fn damp(mut atoms: ResMut<Atom>, bench: Res<Bench>) {
    for v in atoms.vel.iter_mut() {
        *v = v.map(|c| c * bench.keep);
    }
}

fn edit<T: 'static>(app: &mut App, f: impl FnOnce(&mut T)) {
    let cell = app.get_mut_resource(TypeId::of::<T>()).unwrap();
    f(cell.borrow_mut().downcast_mut::<T>().unwrap());
}

/// Settle `layers` parcels flat, tilt gravity, both damped, then release for 20 ms.
fn incline(layers: usize, slope: f64) -> Outcome {
    let width = WIDTH as f64 * DX;
    let height = layers as f64 * DX;
    let config = format!(
        r#"
[domain]
x_low = 0.0
x_high = {width}
y_low = 0.0
y_high = {width}
z_low = -0.02
z_high = {top}
boundary_x = "periodic"
boundary_y = "periodic"
boundary_z = "fixed"
[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.0156
[gravity]
gz = -{G}
[[sph.materials]]
name = "glass"
mu_s = {MU_S}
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
region_max = [{width}, {width}, 0.0]
spacing = {DX}
frozen = true
[[sph.insert]]
material = "glass"
region_min = [0.0, 0.0, 0.0]
region_max = [{width}, {width}, {height}]
spacing = {DX}
[[run]]
steps = {steps}
thermo = {steps}
dt = {DT:e}
"#,
        top = height + 4.0 * DX,
        steps = 4 * PHASE_STEPS,
    );
    let mut app = App::new();
    app.add_resource(Config::from_str(&config));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: None,
    });
    app.add_resource(Bench {
        keep: 0.97,
        floor: [0.0; 3],
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app.add_update_system(
        floor_force.label("floor_force").before("sph_freeze"),
        ParticleSimScheduleSet::PostForce,
    );
    app.add_update_system(
        damp.label("damp").after("sph_freeze"),
        ParticleSimScheduleSet::PostForce,
    );
    app.prepare();
    let advance = |app: &mut App| {
        for _ in 0..PHASE_STEPS {
            app.run();
        }
    };

    advance(&mut app);
    edit::<SphGravity>(&mut app, |gravity| gravity.g = [G * slope, 0.0, -G]);
    advance(&mut app);
    edit::<Bench>(&mut app, |bench| {
        *bench = Bench {
            keep: 1.0,
            floor: [0.0; 3],
        }
    });
    advance(&mut app);

    let atoms = app.get_resource_ref::<Atom>().unwrap();
    let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
    let sph = registry.expect::<SphAtom>("incline");
    let (mut lowest, mut all) = (Vec::new(), Vec::new());
    for i in 0..atoms.nlocal() as usize {
        if sph.is_boundary[i] <= 0.5 {
            all.push(atoms.vel[i][0]);
            if atoms.pos[i][2] < DX {
                lowest.push(atoms.vel[i][0]);
            }
        }
    }
    assert_eq!(all.len(), WIDTH * WIDTH * layers);
    let average = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    let floor = app.get_resource_ref::<Bench>().unwrap().floor;
    Outcome {
        slip: average(&lowest),
        mean: average(&all),
        traction_ratio: -floor[0] / floor[2],
    }
}

#[test]
fn thin_bed_holds_below_the_friction_limit() {
    for (layers, slope) in [(3, 0.30), (3, 0.37), (6, 0.37)] {
        let out = incline(layers, slope);
        assert!(
            out.slip.abs() < 1.0e-4 && out.mean.abs() < 1.0e-4,
            "{layers} layers at slope {slope}: floor slip {:.2e} m/s, mean {:.2e} m/s",
            out.slip,
            out.mean
        );
        assert!(
            (out.traction_ratio - slope).abs() < 0.01 * slope,
            "{layers} layers at slope {slope}: floor traction ratio {:.4}",
            out.traction_ratio
        );
    }
}

#[test]
fn thin_bed_flows_above_the_friction_limit() {
    for (layers, slope) in [(3, 0.40), (6, 0.40), (3, 0.45)] {
        let out = incline(layers, slope);
        let free_fall = G * (slope - MU_S) * PHASE_STEPS as f64 * DT;
        assert!(
            out.mean > 0.2 * free_fall && out.mean < 1.1 * free_fall,
            "{layers} layers at slope {slope}: mean {:.2e} m/s, frictional limit {free_fall:.2e} m/s",
            out.mean
        );
        assert!(
            (MU_S - 0.02..slope).contains(&out.traction_ratio),
            "{layers} layers at slope {slope}: floor traction ratio {:.4}",
            out.traction_ratio
        );
    }
}
