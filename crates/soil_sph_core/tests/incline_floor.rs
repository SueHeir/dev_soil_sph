//! A thin bed must stay at rest on a frozen floor below `tan θ = μ_s` and flow above it.

#![cfg(not(feature = "mpi_backend"))]

use soil_sph_core::prelude::*;
use std::any::TypeId;

const MU_S: f64 = 0.38;
const G: f64 = 9.81;
const DX: f64 = 0.005;
const WIDTH: usize = 4;
const DT: f64 = 2.5e-5;
const FLAT_STEPS: usize = 400;
const TILT_STEPS: usize = 1600;
const FREE_STEPS: usize = 800;

/// Velocity factor per step and the floor force summed over the measured steps.
struct Bench {
    keep: f64,
    floor: [f64; 3],
}

/// Bed state after the free phase.
struct Outcome {
    slip: f64,
    mean: f64,
    gain: f64,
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

/// Mean downslope velocity of the lowest bed layer and of the whole bed.
fn downslope_velocity(app: &App) -> (f64, f64) {
    let atoms = app.get_resource_ref::<Atom>().unwrap();
    let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
    let sph = registry.expect::<SphAtom>("downslope_velocity");
    let (mut lowest, mut all) = (Vec::new(), Vec::new());
    for i in 0..atoms.nlocal() as usize {
        if sph.is_boundary[i] <= 0.5 {
            all.push(atoms.vel[i][0]);
            if atoms.pos[i][2] < DX {
                lowest.push(atoms.vel[i][0]);
            }
        }
    }
    let average = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    (average(&lowest), average(&all))
}

/// Settle `layers` parcels flat, tilt gravity, both damped, then release for `FREE_STEPS`.
fn incline(layers: usize, slope: f64, wall: &str) -> Outcome {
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
{wall}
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
        steps = 2 * (FLAT_STEPS + TILT_STEPS + FREE_STEPS),
    );
    let mut app = App::new();
    app.add_resource(Config::from_str(&config));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: None,
    });
    app.add_resource(Bench {
        keep: 0.98,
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
    let advance = |app: &mut App, steps: usize| {
        for _ in 0..steps {
            app.run();
        }
    };

    advance(&mut app, FLAT_STEPS);
    edit::<SphGravity>(&mut app, |gravity| gravity.g = [G * slope, 0.0, -G]);
    advance(&mut app, TILT_STEPS);
    let (_, released) = downslope_velocity(&app);
    edit::<Bench>(&mut app, |bench| {
        *bench = Bench {
            keep: 1.0,
            floor: [0.0; 3],
        }
    });
    advance(&mut app, FREE_STEPS);

    let (slip, mean) = downslope_velocity(&app);
    let floor = app.get_resource_ref::<Bench>().unwrap().floor;
    Outcome {
        slip,
        mean,
        gain: mean - released,
        traction_ratio: -floor[0] / floor[2],
    }
}

#[test]
fn thin_bed_holds_below_the_friction_limit() {
    for (layers, slope) in [(3, 0.30), (3, 0.37), (6, 0.36)] {
        let out = incline(layers, slope, "");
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
    for (layers, slope) in [(3, 0.40), (6, 0.40)] {
        let out = incline(layers, slope, "");
        let free_fall = G * (slope - MU_S) * FREE_STEPS as f64 * DT;
        assert!(
            out.gain > 0.2 * free_fall && out.gain < free_fall,
            "{layers} layers at slope {slope}: gained {:.2e} m/s, frictional limit {free_fall:.2e} m/s",
            out.gain
        );
        assert!(
            (MU_S - 0.02..slope).contains(&out.traction_ratio),
            "{layers} layers at slope {slope}: floor traction ratio {:.4}",
            out.traction_ratio
        );
    }
}

#[test]
fn smooth_floor_slips_at_its_own_friction_limit() {
    let mu_w = 0.25;
    let wall = format!("wall_friction = {mu_w}");
    let held = incline(3, 0.24, &wall);
    assert!(
        held.slip.abs() < 1.0e-4 && held.mean.abs() < 1.0e-4,
        "slope 0.24: floor slip {:.2e} m/s, mean {:.2e} m/s",
        held.slip,
        held.mean
    );
    let slope = 0.30;
    let slid = incline(3, slope, &wall);
    let free_fall = G * (slope - mu_w) * FREE_STEPS as f64 * DT;
    assert!(
        slid.gain > 0.5 * free_fall && slid.gain < 1.1 * free_fall,
        "slope {slope}: gained {:.2e} m/s, frictional limit {free_fall:.2e} m/s",
        slid.gain
    );
    assert!(
        slid.slip > 0.8 * slid.mean,
        "slope {slope}: floor slip {:.2e} m/s, mean {:.2e} m/s",
        slid.slip,
        slid.mean
    );
}
