//! # soil_sph_core — dev_soil_sph umbrella crate
//!
//! The batteries-included entry point for the `dev_soil_sph` granular-SPH tier,
//! mirroring `dirt_core` and `peri_core`. Re-exports the sub-crates and provides
//! [`CorePlugins`], [`SphDefaultPlugins`], and [`prelude`] so a simulation is a
//! few lines:
//!
//! ```rust,ignore
//! use soil_sph_core::prelude::*;
//!
//! fn main() {
//!     let mut app = App::new();
//!     app.add_plugins(CorePlugins)        // GRASS+SOIL: input, comm, domain, neighbor, run, print
//!        .add_plugins(SphDefaultPlugins); // SPH: atom column, insertion, Verlet, the two-pass physics
//!     app.start();
//! }
//! ```
//!
//! ## Architecture on the GRASS → SOIL stack
//!
//! ```text
//! GRASS   framework: App / Plugin / Scheduler / IO / MPI / coupling    (no particles)
//!   └─ SOIL   substrate: Atom, AtomData, domain decomp, halo comm, neighbor lists
//!        ├─ DIRT            DEM physics (pairwise contact)
//!        ├─ dev_soil_peri   peridynamics (bond forces, fracture)
//!        └─ dev_soil_sph    granular-continuum SPH (kernels + μ(I) + KT)  ← this tier
//! ```
//!
//! Neighbor search, domain decomposition, halo exchange, migration, Velocity-Verlet
//! integration, I/O, and MPI all live in SOIL and GRASS. `dev_soil_sph` is a thin
//! physics tier split into five crates:
//!
//! | Crate | Responsibility |
//! |---|---|
//! | [`soil_sph_atom`] | `SphAtom` SoA `AtomData` column (`#[forward]`/`#[zero]` comm contracts), `SphMaterialTable`, lattice insertion |
//! | [`soil_sph_kernel`] | Pure 2D/3D Wendland C2 smoothing kernel `W` and analytic gradient `∇W` |
//! | [`soil_sph_constitutive`] | Pure, substrate-free Dunatunga–Kamrin elasto-viscoplastic μ(I) return map, granular EOS, and Lun/Gidaspow kinetic-theory closure |
//! | [`soil_sph_physics`] | Two-pass gather SPH pipeline (`PreForce` density/velgrad/conduction/constitutive + mid-step `forward_comm_borders` → `Force` momentum) |
//! | `soil_sph_core` | Umbrella re-exports, [`CorePlugins`], [`SphDefaultPlugins`], and [`prelude`] |
//!
//! `CorePlugins` is a verbatim replica of the generic GRASS+SOIL infrastructure
//! group (it contains no physics), so `dev_soil_sph` does not depend on DIRT.
//! Cross-substrate coupling (e.g. SPH–CFD) lives outside both solvers in a parent
//! app such as `dev_couple_sph_cfd`.

// ── Sub-crate re-exports ─────────────────────────────────────────────────────
pub use soil_sph_atom;
pub use soil_sph_constitutive;
pub use soil_sph_kernel;
pub use soil_sph_physics;
pub use soil_core;
pub use soil_print;
pub use soil_verlet;

use grass_app::prelude::*;

/// Core simulation infrastructure (input, communication, domain decomposition,
/// neighbor lists, groups, run loop, output). Contains no physics.
///
/// Velocity Verlet integration is **not** included here — `SphDefaultPlugins`
/// adds it.
pub struct CorePlugins;

impl PluginGroup for CorePlugins {
    fn build(self) -> PluginGroupBuilder {
        PluginGroupBuilder::start::<Self>()
            .add(|app: &mut App| {
                app.set_warning_fn(soil_core::verlet_schedule_warnings);
            })
            .add(soil_core::InputPlugin)
            .add(soil_core::CommunicationPlugin)
            .add(soil_core::DomainPlugin)
            .add(soil_core::NeighborPlugin)
            .add(soil_core::GroupPlugin)
            .add(soil_core::RunPlugin)
            .add(soil_print::PrintPlugin)
    }
}

/// The default dev_soil_sph SPH physics group, in registration order:
/// - [`SphAtomPlugin`](soil_sph_atom::SphAtomPlugin) — the `SphAtom` column + material table
/// - [`SphAtomInsertPlugin`](soil_sph_atom::SphAtomInsertPlugin) — lattice particle insertion
/// - [`VelocityVerletPlugin`](soil_verlet::VelocityVerletPlugin) — translational integration
/// - [`SphPhysicsPlugin`](soil_sph_physics::SphPhysicsPlugin) — the two-pass SPH pipeline
pub struct SphDefaultPlugins;

impl PluginGroup for SphDefaultPlugins {
    fn build(self) -> PluginGroupBuilder {
        PluginGroupBuilder::start::<Self>()
            .add(soil_sph_atom::SphAtomPlugin)
            .add(soil_sph_atom::SphAtomInsertPlugin)
            .add(soil_verlet::VelocityVerletPlugin::new())
            .add(soil_sph_physics::SphPhysicsPlugin)
    }
}

/// The dev_soil_sph prelude — `use soil_sph_core::prelude::*;` for everything a simulation needs.
pub mod prelude {
    pub use crate::{CorePlugins, SphDefaultPlugins};

    // dev_soil_sph types
    pub use soil_sph_atom::{
        SphAtom, SphAtomInsertPlugin, SphAtomPlugin, SphConfig, SphInsertConfig, SphMaterialConfig,
        SphMaterialTable,
    };
    pub use soil_sph_constitutive::{
        kt_conductivity, kt_cooling_rate, kt_pressure, kt_production_rate, kt_shear_viscosity,
        pair_correlation, pressure, two_branch_stress, update_stress, MaterialParams, StressOut,
        TwoBranchStress,
    };
    pub use soil_sph_kernel::Kernel;
    pub use soil_sph_physics::{
        density_floor, granular_knudsen, is_dilute_ballistic, SphDiluteGuard, SphGravity,
        SphGravityPlugin, SphPhysicsPlugin, SphPlateForce, SphRigidBodies, SphRigidBody,
        SphRigidBodyPlugin,
    };

    // Derive macros (multi-stage runs, etc.)
    pub use grass_derive::{ScheduleSet, StageEnum};
    pub use soil_derive::AtomData;

    // Core framework / substrate (glob)
    pub use grass_app::prelude::*;
    pub use grass_scheduler::prelude::*;
    pub use soil_core::ParticleSimScheduleSet;
    pub use soil_core::*;
    pub use soil_print::*;
    pub use soil_verlet::*;
}

#[cfg(test)]
mod tests {
    use super::prelude::*;

    fn seeded_app(toml_cfg: &str) -> App {
        let mut app = App::new();
        app.add_resource(Config::from_str(toml_cfg));
        app.add_resource(Input {
            filename: String::new(),
            output_dir: None,
        });
        app
    }

    #[test]
    fn expanding_hot_ejecta_preserves_positivity_knudsen_cutoff_and_mass() {
        let cfg = r#"
[comm]
processors_x = 1
processors_y = 1
processors_z = 1

[domain]
x_low = -0.05
x_high = 0.05
y_low = -0.05
y_high = 0.05
z_low = -0.05
z_high = 0.05
boundary_x = "fixed"
boundary_y = "fixed"
boundary_z = "fixed"

[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.02

[sph]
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
restitution = 0.7

[[sph.insert]]
material = "glass"
region_min = [-0.015, -0.015, -0.015]
region_max = [0.015, 0.015, 0.015]
spacing = 0.005
rest_density = 60.0
initial_temperature = 0.2

[[run]]
name = "expand"
steps = 80
dt = 2.0e-5
"#;

        #[derive(Default)]
        struct EjectaStats {
            initial_mass: f64,
            min_rho_seen: f64,
            ballistic_zeroed: usize,
            any_nonfinite: bool,
        }

        fn init_radial_expansion(
            mut atoms: ResMut<Atom>,
            registry: Res<AtomDataRegistry>,
            mut stats: ResMut<EjectaStats>,
        ) {
            let sph = registry.expect::<SphAtom>("init_radial_expansion");
            let n = atoms.nlocal() as usize;
            let mut m_tot = 0.0;
            for i in 0..n {
                let p = atoms.pos[i];
                // Strong radial expansion (div v = 3000 1/s) to force rapid dilation
                // into the dilute ballistic regime and test the rho >= rho_min floor.
                atoms.vel[i] = [1000.0 * p[0], 1000.0 * p[1], 1000.0 * p[2]];
                m_tot += sph.particle_mass[i];
            }
            stats.initial_mass = m_tot;
            stats.min_rho_seen = f64::INFINITY;
        }

        fn check_ejecta(
            atoms: Res<Atom>,
            registry: Res<AtomDataRegistry>,
            table: Res<SphMaterialTable>,
            guard: Res<SphDiluteGuard>,
            mut stats: ResMut<EjectaStats>,
        ) {
            let sph = registry.expect::<SphAtom>("check_ejecta");
            let n = atoms.nlocal() as usize;
            let mat = &table.params[0];
            for i in 0..n {
                let rho = sph.density[i];
                let t = sph.temperature[i];
                if !rho.is_finite()
                    || !t.is_finite()
                    || !sph.pressure[i].is_finite()
                    || atoms.pos[i].iter().any(|x| !x.is_finite())
                    || atoms.vel[i].iter().any(|v| !v.is_finite())
                {
                    stats.any_nonfinite = true;
                }
                stats.min_rho_seen = stats.min_rho_seen.min(rho);
                if is_dilute_ballistic(rho, sph.h[i], mat, &guard) && t == 0.0 {
                    stats.ballistic_zeroed += 1;
                }
            }
        }

        let mut app = seeded_app(cfg);
        app.add_plugins(CorePlugins)
            .add_plugins(SphDefaultPlugins);
        app.add_resource(EjectaStats::default());
        app.add_setup_system(init_radial_expansion, ScheduleSetupSet::PostSetup);
        app.add_update_system(check_ejecta, ParticleSimScheduleSet::PostFinalIntegration);
        app.start();

        let stats = app.get_resource_ref::<EjectaStats>().unwrap();
        let atoms = app.get_resource_ref::<Atom>().unwrap();
        let reg = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let sph = reg.expect::<SphAtom>("final_check");
        let table = app.get_resource_ref::<SphMaterialTable>().unwrap();
        let guard = app.get_resource_ref::<SphDiluteGuard>().unwrap();
        let rho_min = density_floor(&table.params[0], &guard);

        assert!(!stats.any_nonfinite, "non-finite state encountered during ejecta expansion");
        assert!(
            stats.min_rho_seen >= rho_min,
            "density {} crossed below rho_min {}",
            stats.min_rho_seen,
            rho_min
        );
        assert!(
            stats.ballistic_zeroed > 0,
            "expected dilute ballistic Knudsen T_g cutoff to activate during expansion"
        );
        let final_mass: f64 = (0..atoms.nlocal() as usize)
            .map(|i| sph.particle_mass[i])
            .sum();
        assert!(
            (final_mass - stats.initial_mass).abs() / stats.initial_mass < 1e-14,
            "mass drift: init={}, final={}",
            stats.initial_mass,
            final_mass
        );
    }

    #[test]
    fn coupled_6dof_rigid_body_impact_adami_rigidity_and_mass_conservation() {
        let cfg = r#"
[comm]
processors_x = 1
processors_y = 1
processors_z = 1

[domain]
x_low = -0.03
x_high = 0.03
y_low = -0.03
y_high = 0.03
z_low = -0.015
z_high = 0.08
boundary_x = "periodic"
boundary_y = "periodic"
boundary_z = "fixed"

[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.02

[gravity]
gx = 0.0
gy = 0.0
gz = -9.81

[sph]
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
restitution = 0.7

# Static floor (is_boundary = 1.0)
[[sph.insert]]
material = "glass"
region_min = [-0.03, -0.03, -0.01]
region_max = [0.03, 0.03, 0.0]
spacing = 0.005
frozen = true

# Granular bed (fluid)
[[sph.insert]]
material = "glass"
region_min = [-0.03, -0.03, 0.0]
region_max = [0.03, 0.03, 0.02]
spacing = 0.005
rest_density = 1500.0
hydrostatic_init = true

# Rigid impactor block (will be attached to 6-DOF rigid body in PostSetup)
[[sph.insert]]
material = "glass"
region_min = [-0.01, -0.005, 0.02]
region_max = [0.01, 0.01, 0.03]
spacing = 0.005
frozen = true

[[run]]
name = "impact"
steps = 80
dt = 1.5e-5
"#;

        #[derive(Default)]
        struct ImpactStats {
            fluid_mass0: f64,
            body_mass0: f64,
            pair_tags: (u32, u32),
            pair_dist0: f64,
            max_body_pressure: f64,
            max_upward_reaction: f64,
            max_rigidity_err: f64,
            any_nonfinite: bool,
        }

        fn setup_rigid_body(
            mut atoms: ResMut<Atom>,
            registry: Res<AtomDataRegistry>,
            mut rbs: ResMut<SphRigidBodies>,
            mut stats: ResMut<ImpactStats>,
        ) {
            let mut sph = registry.expect_mut::<SphAtom>("setup_rigid_body");
            let n = atoms.nlocal() as usize;
            let mut rb_indices = Vec::new();
            let mut rb_pos = Vec::new();
            let mut rb_mass = Vec::new();
            let mut fluid_m = 0.0;
            for i in 0..n {
                if sph.is_boundary[i] <= 0.5 {
                    fluid_m += sph.particle_mass[i];
                } else if atoms.pos[i][2] > 0.015 {
                    rb_indices.push(i);
                    rb_pos.push(atoms.pos[i]);
                    rb_mass.push(sph.particle_mass[i]);
                }
            }
            assert!(rb_indices.len() >= 4, "expected multi-particle rigid body");
            let body = SphRigidBody::from_particles(
                0,
                &rb_pos,
                &rb_mass,
                [0.0, 0.0, -0.5],
                [2.0, -1.0, 0.5],
            );
            stats.fluid_mass0 = fluid_m;
            stats.body_mass0 = body.mass;
            let id = rbs.add(body);
            rbs.attach_particles(id, &mut atoms, &mut sph, &rb_indices);
            let a = rb_indices[0];
            let b = *rb_indices.last().unwrap();
            stats.pair_tags = (atoms.tag[a], atoms.tag[b]);
            let dx = [
                atoms.pos[a][0] - atoms.pos[b][0],
                atoms.pos[a][1] - atoms.pos[b][1],
                atoms.pos[a][2] - atoms.pos[b][2],
            ];
            stats.pair_dist0 = (dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]).sqrt();
        }

        fn monitor_impact(
            atoms: Res<Atom>,
            registry: Res<AtomDataRegistry>,
            rbs: Res<SphRigidBodies>,
            mut stats: ResMut<ImpactStats>,
        ) {
            let sph = registry.expect::<SphAtom>("monitor_impact");
            let n = atoms.nlocal() as usize;
            let mut pos_a = None;
            let mut pos_b = None;
            for i in 0..n {
                if !sph.density[i].is_finite()
                    || !sph.pressure[i].is_finite()
                    || atoms.pos[i].iter().any(|x| !x.is_finite())
                    || atoms.vel[i].iter().any(|v| !v.is_finite())
                {
                    stats.any_nonfinite = true;
                }
                if sph.rigid_body_id[i] > 0.5 {
                    stats.max_body_pressure = stats.max_body_pressure.max(sph.pressure[i]);
                }
                if atoms.tag[i] == stats.pair_tags.0 {
                    pos_a = Some(atoms.pos[i]);
                }
                if atoms.tag[i] == stats.pair_tags.1 {
                    pos_b = Some(atoms.pos[i]);
                }
            }
            if let Some(body) = rbs.get(1) {
                stats.max_upward_reaction = stats.max_upward_reaction.max(body.fluid_force[2]);
            }
            if let (Some(xa), Some(xb)) = (pos_a, pos_b) {
                let dx = [xa[0] - xb[0], xa[1] - xb[1], xa[2] - xb[2]];
                let d = (dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]).sqrt();
                stats.max_rigidity_err = stats.max_rigidity_err.max((d - stats.pair_dist0).abs());
            }
        }

        let mut app = seeded_app(cfg);
        app.add_plugins(CorePlugins)
            .add_plugins(SphDefaultPlugins)
            .add_plugins(SphGravityPlugin)
            .add_plugins(SphRigidBodyPlugin);
        app.add_resource(ImpactStats::default());
        app.add_setup_system(setup_rigid_body, ScheduleSetupSet::PostSetup);
        app.add_update_system(monitor_impact, ParticleSimScheduleSet::PostFinalIntegration);
        app.start();

        let stats = app.get_resource_ref::<ImpactStats>().unwrap();
        let rbs = app.get_resource_ref::<SphRigidBodies>().unwrap();
        let body = rbs.get(1).expect("rigid body 1");
        let atoms = app.get_resource_ref::<Atom>().unwrap();
        let reg = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let sph = reg.expect::<SphAtom>("final_check");

        assert!(!stats.any_nonfinite, "non-finite state during 6-DOF impact");
        assert!(
            stats.max_upward_reaction > 0.0,
            "expected positive upward bed reaction on impacting 6-DOF body, got {}",
            stats.max_upward_reaction
        );
        assert!(
            stats.max_body_pressure > 0.0,
            "expected positive Adami extrapolated pressure on moving rigid body, got {}",
            stats.max_body_pressure
        );
        assert!(
            stats.max_rigidity_err < 1e-13,
            "rigid-body geometry drifted by {:.3e} m",
            stats.max_rigidity_err
        );
        // Body must decelerate relative to pure free fall: v_z > v0 + g * t.
        let t_total = 80.0 * 1.5e-5;
        let v_freefall = -0.5 - 9.81 * t_total;
        assert!(
            body.vel[2] > v_freefall,
            "body vel_z={} did not decelerate vs freefall {}",
            body.vel[2],
            v_freefall
        );
        let final_fluid_m: f64 = (0..atoms.nlocal() as usize)
            .filter(|&i| sph.is_boundary[i] <= 0.5)
            .map(|i| sph.particle_mass[i])
            .sum();
        assert!(
            (final_fluid_m - stats.fluid_mass0).abs() / stats.fluid_mass0 < 1e-14,
            "fluid mass drift"
        );
        assert!((body.mass - stats.body_mass0).abs() < 1e-14);
    }
}
