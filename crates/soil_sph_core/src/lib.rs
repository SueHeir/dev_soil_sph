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
//! | `soil_sph_core` | Umbrella re-exports, [`CorePlugins`], [`SphDefaultPlugins`], [`prelude`], and the [`free_surface`] profile / front-kinematics diagnostic plugin |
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

pub mod free_surface;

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

    // Free-surface profile / front-kinematics diagnostics
    pub use crate::free_surface::{
        accumulate_surface_profile, arrest_time, contiguous_toe, normalized_profile_area,
        outermost_toe, profile_center_height, profile_csv, profile_max, reduce_surface_sample,
        FreeSurfaceProfileConfig, FreeSurfaceProfilePlugin, FreeSurfaceProfiler, FrontState,
        ProfileGrid, SnapshotRequest, SurfaceSample,
    };

    // dev_soil_sph types
    pub use soil_sph_atom::{
        SphAtom, SphAtomInsertPlugin, SphAtomPlugin, SphConfig, SphFluidConfig, SphInsertConfig,
        SphMaterialConfig, SphMaterialTable,
    };
    pub use soil_sph_constitutive::{
        kt_conductivity, kt_cooling_rate, kt_pressure, kt_production_rate, kt_shear_viscosity,
        marrone_delta_sph_drho_dt, morris_viscous_force, pair_correlation, pressure,
        tait_density_from_pressure, tait_dp_drho, tait_hydrostatic_density, tait_pressure,
        two_branch_stress, update_stress, ConstitutiveModel, MaterialParams, NewtonianFluidParams,
        StressOut, TwoBranchStress,
    };
    pub use soil_sph_kernel::Kernel;
    pub use soil_sph_physics::{
        density_floor, granular_knudsen, is_dilute_ballistic, is_open_boundary,
        mls_ghost_node_interpolate, model_density_floor, GhostNodeEstimate, OpenBoundaryKind,
        OpenBoundaryZone, OpenBoundaryZoneConfig, PressureBc, SphDiluteGuard, SphGravity,
        SphGravityPlugin, SphOpenBoundaries, SphOpenBoundaryPlugin, SphPhysicsPlugin,
        SphPlateForce, SphRigidBodies, SphRigidBody, SphRigidBodyPlugin, VelocityBc,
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

    #[test]
    fn newtonian_hydrostatic_column_matches_analytical_tait_profile() {
        let cfg = r#"
[comm]
processors_x = 1
processors_y = 1
processors_z = 1

[domain]
x_low = 0.0
x_high = 0.04
y_low = 0.0
y_high = 0.04
z_low = -0.04
z_high = 0.14
boundary_x = "periodic"
boundary_y = "periodic"
boundary_z = "fixed"

[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.032

[gravity]
gx = 0.0
gy = 0.0
gz = -9.81

[sph]
[[sph.fluids]]
name = "water"
rho_0 = 1000.0
c_0 = 20.0
gamma = 7.0
mu = 1.002e-3
delta_sph = 0.1

[[sph.insert]]
material = "water"
region_min = [0.0, 0.0, -0.03]
region_max = [0.04, 0.04, 0.0]
spacing = 0.01
frozen = true

[[sph.insert]]
material = "water"
region_min = [0.0, 0.0, 0.0]
region_max = [0.04, 0.04, 0.10]
spacing = 0.01
hydrostatic_init = true

[[run]]
name = "hydrostatic"
steps = 400
dt = 1.5e-4
"#;

        let mut app = seeded_app(cfg);
        app.add_plugins(CorePlugins)
            .add_plugins(SphDefaultPlugins)
            .add_plugins(SphGravityPlugin);
        app.start();

        let atoms = app.get_resource_ref::<Atom>().unwrap();
        let reg = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let sph = reg.expect::<SphAtom>("hydrostatic_check");
        let n = atoms.nlocal() as usize;

        let z_top = 0.10;
        let rho0 = 1000.0;
        let g = 9.81;
        let mut l2_err2 = 0.0;
        let mut l2_ref2 = 0.0;
        let mut max_speed = 0.0f64;
        let mut max_drho_rel = 0.0f64;
        let mut n_interior = 0usize;

        for i in 0..n {
            if sph.is_boundary[i] > 0.5 {
                continue;
            }
            let z = atoms.pos[i][2];
            let v = atoms.vel[i];
            let speed = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            max_speed = max_speed.max(speed);
            max_drho_rel = max_drho_rel.max((sph.density[i] - rho0).abs() / rho0);
            assert!(sph.pressure[i].is_finite() && sph.density[i].is_finite());

            // Check interior layers (exclude top free-surface particle layer where
            // kernel support is truncated).
            if z < z_top - 0.015 {
                let p_exact = rho0 * g * (z_top - z);
                let err = sph.pressure[i] - p_exact;
                l2_err2 += err * err;
                l2_ref2 += p_exact * p_exact;
                n_interior += 1;
            }
        }
        assert!(n_interior > 0);
        let rel_l2 = (l2_err2 / l2_ref2).sqrt();
        assert!(
            rel_l2 < 0.03,
            "hydrostatic pressure L2 relative error {:.4} exceeded 3%",
            rel_l2
        );
        assert!(
            max_drho_rel < 0.01,
            "weak compressibility violated: max |Δρ|/ρ_0 = {:.4}",
            max_drho_rel
        );
        assert!(
            max_speed < 0.05,
            "hydrostatic column not quiescent: max speed = {:.4} m/s",
            max_speed
        );
    }

    #[test]
    fn newtonian_couette_flow_matches_analytical_linear_profile() {
        // Laminar plane Couette flow: H = 0.01 m, U = 0.01 m/s, ν = 1e-4 m²/s (Re = 1).
        // Diffusion time τ = H² / (π² ν) ≈ 0.101 s; 1000 steps × 5e-4 s = 0.5 s ≈ 5τ.
        let cfg = r#"
[comm]
processors_x = 1
processors_y = 1
processors_z = 1

[domain]
x_low = 0.0
x_high = 0.006
y_low = 0.0
y_high = 0.004
z_low = -0.0035
z_high = 0.0135
boundary_x = "periodic"
boundary_y = "periodic"
boundary_z = "fixed"

[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.0032

[sph]
[[sph.fluids]]
name = "viscous"
rho_0 = 1000.0
c_0 = 0.1
gamma = 7.0
mu = 0.1
delta_sph = 0.1
p_background = 0.0
clamp_negative_pressure = false
no_slip_walls = true

# Bottom stationary wall (3 layers: z in [-0.003, 0.0])
[[sph.insert]]
material = "viscous"
region_min = [0.0, 0.0, -0.00301]
region_max = [0.006, 0.004, 0.0]
spacing = 0.001
frozen = true

# Fluid channel (10 layers: z in [0.0, 0.01])
[[sph.insert]]
material = "viscous"
region_min = [0.0, 0.0, 0.0]
region_max = [0.006, 0.004, 0.01]
spacing = 0.001

# Top moving wall (3 layers: z in [0.01, 0.013], U_x = 0.01 m/s)
[[sph.insert]]
material = "viscous"
region_min = [0.0, 0.0, 0.01]
region_max = [0.006, 0.004, 0.01301]
spacing = 0.001
frozen = true
boundary_velocity = [0.01, 0.0, 0.0]

[[run]]
name = "couette"
steps = 1600
dt = 3.0e-4
"#;

        let mut app = seeded_app(cfg);
        app.add_plugins(CorePlugins)
            .add_plugins(SphDefaultPlugins);
        app.start();

        let atoms = app.get_resource_ref::<Atom>().unwrap();
        let reg = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let sph = reg.expect::<SphAtom>("couette_check");
        let n = atoms.nlocal() as usize;

        let h_chan = 0.01;
        let u_top = 0.01;
        let mut l2_err2 = 0.0;
        let mut l2_ref2 = 0.0;
        let mut max_transverse = 0.0f64;

        for i in 0..n {
            if sph.is_boundary[i] > 0.5 {
                continue;
            }
            let z = atoms.pos[i][2];
            let vx = atoms.vel[i][0];
            let v_exact = u_top * (z / h_chan);
            let err = vx - v_exact;
            l2_err2 += err * err;
            l2_ref2 += v_exact * v_exact;
            max_transverse = max_transverse
                .max(atoms.vel[i][1].abs())
                .max(atoms.vel[i][2].abs());
        }
        let rel_l2 = (l2_err2 / l2_ref2).sqrt();
        assert!(
            rel_l2 < 0.02,
            "Couette velocity L2 relative error {:.4} exceeded 2%",
            rel_l2
        );
        assert!(
            max_transverse < 5.0e-3 * u_top,
            "Couette transverse velocity {:.3e} exceeded 5e-3 U",
            max_transverse
        );
    }

    #[test]
    fn newtonian_poiseuille_flow_matches_analytical_parabolic_profile() {
        // Laminar plane Poiseuille flow: H = 0.01 m, ν = 1e-4 m²/s, F_x = 0.08 m/s².
        // Exact v_x(z) = (F_x / 2ν) z (H − z), v_max = F_x H² / (8 ν) = 0.01 m/s (Re = 1).
        let cfg = r#"
[comm]
processors_x = 1
processors_y = 1
processors_z = 1

[domain]
x_low = 0.0
x_high = 0.006
y_low = 0.0
y_high = 0.004
z_low = -0.0035
z_high = 0.0135
boundary_x = "periodic"
boundary_y = "periodic"
boundary_z = "fixed"

[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.0032

[gravity]
gx = 0.08
gy = 0.0
gz = 0.0

[sph]
[[sph.fluids]]
name = "viscous"
rho_0 = 1000.0
c_0 = 0.1
gamma = 7.0
mu = 0.1
delta_sph = 0.1
p_background = 0.0
clamp_negative_pressure = false
no_slip_walls = true

# Bottom stationary wall (3 layers)
[[sph.insert]]
material = "viscous"
region_min = [0.0, 0.0, -0.00301]
region_max = [0.006, 0.004, 0.0]
spacing = 0.001
frozen = true

# Fluid channel (10 layers)
[[sph.insert]]
material = "viscous"
region_min = [0.0, 0.0, 0.0]
region_max = [0.006, 0.004, 0.01]
spacing = 0.001

# Top stationary wall (3 layers)
[[sph.insert]]
material = "viscous"
region_min = [0.0, 0.0, 0.01]
region_max = [0.006, 0.004, 0.01301]
spacing = 0.001
frozen = true

[[run]]
name = "poiseuille"
steps = 1800
dt = 3.0e-4
"#;

        let mut app = seeded_app(cfg);
        app.add_plugins(CorePlugins)
            .add_plugins(SphDefaultPlugins)
            .add_plugins(SphGravityPlugin);
        app.start();

        let atoms = app.get_resource_ref::<Atom>().unwrap();
        let reg = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let sph = reg.expect::<SphAtom>("poiseuille_check");
        let n = atoms.nlocal() as usize;

        let h_chan = 0.01;
        let nu = 1.0e-4;
        let fx = 0.08;
        let v_max_exact = fx * h_chan * h_chan / (8.0 * nu);
        let mut l2_err2 = 0.0;
        let mut l2_ref2 = 0.0;
        let mut v_max_num = 0.0f64;

        for i in 0..n {
            if sph.is_boundary[i] > 0.5 {
                continue;
            }
            let z = atoms.pos[i][2];
            let vx = atoms.vel[i][0];
            v_max_num = v_max_num.max(vx);
            let v_exact = (fx / (2.0 * nu)) * z * (h_chan - z);
            let err = vx - v_exact;
            l2_err2 += err * err;
            l2_ref2 += v_exact * v_exact;
        }
        let rel_l2 = (l2_err2 / l2_ref2).sqrt();
        assert!(
            rel_l2 < 0.05,
            "Poiseuille velocity L2 relative error {:.4} exceeded 5%",
            rel_l2
        );
        let peak_rel_err = (v_max_num - v_max_exact).abs() / v_max_exact;
        assert!(
            peak_rel_err < 0.04,
            "Poiseuille centerline peak error {:.4} (num={:.5}, exact={:.5})",
            peak_rel_err,
            v_max_num,
            v_max_exact
        );
    }

    #[test]
    fn newtonian_2d_dambreak_surge_front_and_invariants() {
        // Quasi-2D water dam break (periodic y of width 3Δ):
        // Column L_0 = 0.10 m, H_0 = 0.10 m in tank x in [0.0, 0.40] m.
        // Run to t* = t * sqrt(g / H_0) ≈ 1.2 (t ≈ 0.121 s).
        let cfg = r#"
[comm]
processors_x = 1
processors_y = 1
processors_z = 1

[domain]
x_low = -0.04
x_high = 0.44
y_low = 0.0
y_high = 0.04
z_low = -0.04
z_high = 0.22
boundary_x = "fixed"
boundary_y = "periodic"
boundary_z = "fixed"

[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.032

[gravity]
gx = 0.0
gy = 0.0
gz = -9.81

[sph]
[[sph.fluids]]
name = "water"
rho_0 = 1000.0
c_0 = 20.0
gamma = 7.0
mu = 1.002e-3
delta_sph = 0.1

# Frozen floor (3 layers below z = 0)
[[sph.insert]]
material = "water"
region_min = [-0.03, 0.0, -0.03]
region_max = [0.43, 0.04, 0.0]
spacing = 0.01
frozen = true

# Left wall (3 layers x in [-0.03, 0.0])
[[sph.insert]]
material = "water"
region_min = [-0.03, 0.0, 0.0]
region_max = [0.0, 0.04, 0.18]
spacing = 0.01
frozen = true

# Right wall (3 layers x in [0.40, 0.43])
[[sph.insert]]
material = "water"
region_min = [0.40, 0.0, 0.0]
region_max = [0.43, 0.04, 0.18]
spacing = 0.01
frozen = true

# Water column (L_0 = 0.10 m, H_0 = 0.10 m)
[[sph.insert]]
material = "water"
region_min = [0.0, 0.0, 0.0]
region_max = [0.10, 0.04, 0.10]
spacing = 0.01
hydrostatic_init = true

[[run]]
name = "dambreak"
steps = 800
dt = 1.5e-4
"#;

        #[derive(Default)]
        struct DamStats {
            mass0: f64,
            any_nonfinite: bool,
        }

        fn record_mass0(
            atoms: Res<Atom>,
            reg: Res<AtomDataRegistry>,
            mut stats: ResMut<DamStats>,
        ) {
            let sph = reg.expect::<SphAtom>("record_mass0");
            stats.mass0 = (0..atoms.nlocal() as usize)
                .filter(|&i| sph.is_boundary[i] <= 0.5)
                .map(|i| sph.particle_mass[i])
                .sum();
        }

        fn check_finite(
            atoms: Res<Atom>,
            reg: Res<AtomDataRegistry>,
            mut stats: ResMut<DamStats>,
        ) {
            let sph = reg.expect::<SphAtom>("check_finite");
            for i in 0..atoms.nlocal() as usize {
                if !sph.density[i].is_finite()
                    || !sph.pressure[i].is_finite()
                    || atoms.pos[i].iter().any(|x| !x.is_finite())
                    || atoms.vel[i].iter().any(|v| !v.is_finite())
                {
                    stats.any_nonfinite = true;
                }
            }
        }

        let mut app = seeded_app(cfg);
        app.add_plugins(CorePlugins)
            .add_plugins(SphDefaultPlugins)
            .add_plugins(SphGravityPlugin);
        app.add_resource(DamStats::default());
        app.add_setup_system(record_mass0, ScheduleSetupSet::PostSetup);
        app.add_update_system(check_finite, ParticleSimScheduleSet::PostFinalIntegration);
        app.start();

        let stats = app.get_resource_ref::<DamStats>().unwrap();
        let atoms = app.get_resource_ref::<Atom>().unwrap();
        let reg = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let sph = reg.expect::<SphAtom>("dambreak_check");
        let n = atoms.nlocal() as usize;

        assert!(!stats.any_nonfinite, "non-finite state during 2-D dam break");

        let l0 = 0.10;
        let h0 = 0.10;
        let mut x_front = 0.0f64;
        let mut z_max = 0.0f64;
        let mut z_min = f64::INFINITY;
        let mut x_min = f64::INFINITY;
        let mut rho_min = f64::INFINITY;
        let mut rho_max = 0.0f64;
        let mut mass_end = 0.0;

        for i in 0..n {
            if sph.is_boundary[i] > 0.5 {
                continue;
            }
            let p = atoms.pos[i];
            x_front = x_front.max(p[0]);
            x_min = x_min.min(p[0]);
            z_max = z_max.max(p[2]);
            z_min = z_min.min(p[2]);
            rho_min = rho_min.min(sph.density[i]);
            rho_max = rho_max.max(sph.density[i]);
            mass_end += sph.particle_mass[i];
        }

        let x_star = x_front / l0;
        let h_star = z_max / h0;
        // At t* = 0.12 * sqrt(9.81 / 0.10) ≈ 1.188, Martin & Moyce (1952) / Ritter
        // dam-break surge front X* is ~2.0–2.8 (well above initial 1.0).
        assert!(
            (1.7..=3.3).contains(&x_star),
            "2-D dam-break surge front X* = {:.3} outside physical band [1.7, 3.3]",
            x_star
        );
        assert!(
            h_star < 0.96,
            "2-D dam-break column height H* = {:.3} did not slump",
            h_star
        );
        assert!(
            z_min > -0.006 && x_min > -0.006,
            "fluid penetrated tank boundary: x_min={:.4}, z_min={:.4}",
            x_min,
            z_min
        );
        assert!(
            (rho_max - 1000.0) / 1000.0 < 0.02,
            "bulk weak compressibility drifted: rho_max = {:.2}",
            rho_max
        );
        assert!(
            rho_min > 850.0,
            "free-surface density dilated excessively: rho_min = {:.2}",
            rho_min
        );
        assert!(
            (mass_end - stats.mass0).abs() / stats.mass0 < 1e-14,
            "fluid mass drift"
        );
    }

    #[test]
    fn open_channel_poiseuille_tafuni_inlet_outlet_recovers_profile_and_pressure_drop() {
        // Open-channel laminar Poiseuille flow (Tafuni et al. 2018 §3.1):
        // H = 0.01 m, L = 0.03 m, ν = 1e-4 m²/s (μ = 0.1 Pa·s, ρ_0 = 1000 kg/m³),
        // U_max = 0.015 m/s, zero body force (g = 0).
        // Analytical: u_x(z) = 4 U_max (z/H)(1 - z/H), dp/dx = -8 μ U_max / H² = -120 Pa/m.
        // Inlet (x in [-0.004, 0]): prescribed parabolic velocity + extrapolated pressure.
        // Outlet (x in [0.03, 0.034]): extrapolated velocity + constant pressure p_out = 50 Pa.
        let cfg = r#"
[comm]
processors_x = 1
processors_y = 1
processors_z = 1

[domain]
x_low = -0.006
x_high = 0.036
y_low = 0.0
y_high = 0.001
z_low = -0.0035
z_high = 0.0135
boundary_x = "fixed"
boundary_y = "periodic"
boundary_z = "fixed"

[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.0032

[sph]
[[sph.fluids]]
name = "viscous"
rho_0 = 1000.0
c_0 = 0.5
gamma = 7.0
mu = 0.1
delta_sph = 0.1
p_background = 0.0
clamp_negative_pressure = false
no_slip_walls = true

# Bottom stationary wall (3 layers spanning inlet + fluid + outlet)
[[sph.insert]]
material = "viscous"
region_min = [-0.004, 0.0, -0.00301]
region_max = [0.034, 0.001, 0.0]
spacing = 0.001
frozen = true

# Top stationary wall (3 layers spanning inlet + fluid + outlet)
[[sph.insert]]
material = "viscous"
region_min = [-0.004, 0.0, 0.01]
region_max = [0.034, 0.001, 0.01301]
spacing = 0.001
frozen = true

# Fluid + inlet buffer + outlet buffer (x in [-0.004, 0.034], z in [0, 0.01])
[[sph.insert]]
material = "viscous"
region_min = [-0.004, 0.0, 0.0]
region_max = [0.034, 0.001, 0.01]
spacing = 0.001
velocity = [0.01, 0.0, 0.0]

[[open_boundary.zones]]
name = "inlet"
kind = "inlet"
material = "viscous"
plane_origin = [0.0, 0.0, 0.0]
normal = [1.0, 0.0, 0.0]
thickness = 0.004
spacing = 0.001
aperture_min = [-1e9, -1e9, 0.0]
aperture_max = [1e9, 1e9, 0.01]
velocity_mode = "parabolic"
v_max = 0.015
profile_axis = 2
axis_min = 0.0
axis_max = 0.01
pressure_mode = "extrapolated"
pressure = 0.0

[[open_boundary.zones]]
name = "outlet"
kind = "outlet"
material = "viscous"
plane_origin = [0.03, 0.0, 0.0]
normal = [-1.0, 0.0, 0.0]
thickness = 0.004
spacing = 0.001
aperture_min = [-1e9, -1e9, 0.0]
aperture_max = [1e9, 1e9, 0.01]
velocity_mode = "extrapolated"
velocity = [0.01, 0.0, 0.0]
velocity_zero_gradient = true
pressure_mode = "constant"
pressure = 0.0

[[run]]
name = "open_poiseuille"
steps = 2000
dt = 2.5e-4
"#;

        let mut app = seeded_app(cfg);
        app.add_plugins(CorePlugins)
            .add_plugins(SphDefaultPlugins)
            .add_plugins(SphOpenBoundaryPlugin);
        app.start();

        let atoms = app.get_resource_ref::<Atom>().unwrap();
        let reg = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let sph = reg.expect::<SphAtom>("open_poiseuille_check");
        let ob = app.get_resource_ref::<SphOpenBoundaries>().unwrap();

        let inlet = ob.get_by_name("inlet").expect("inlet zone");
        let outlet = ob.get_by_name("outlet").expect("outlet zone");
        assert!(
            inlet.total_spawned >= 30,
            "expected dynamic inlet spawning, got {}",
            inlet.total_spawned
        );
        assert!(
            outlet.total_removed >= 30,
            "expected dynamic outlet removal, got {}",
            outlet.total_removed
        );

        let h_chan = 0.01;
        let u_max = 0.015;
        let dp_dx_exact = -8.0 * 0.1 * u_max / (h_chan * h_chan); // -120 Pa/m
        let mut l2_err2 = 0.0;
        let mut l2_ref2 = 0.0;
        let mut sum_x = 0.0;
        let mut sum_p = 0.0;
        let mut sum_xx = 0.0;
        let mut sum_xp = 0.0;
        let mut n_mid = 0usize;

        for i in 0..atoms.nlocal() as usize {
            if sph.is_boundary[i] > 0.5 || is_open_boundary(sph.open_boundary_id[i]) {
                continue;
            }
            let x = atoms.pos[i][0];
            let z = atoms.pos[i][2];
            if !(0.005..=0.025).contains(&x) {
                continue;
            }
            let vx = atoms.vel[i][0];
            let eta = z / h_chan;
            let v_exact = 4.0 * u_max * eta * (1.0 - eta);
            let err = vx - v_exact;
            l2_err2 += err * err;
            l2_ref2 += v_exact * v_exact;

            sum_x += x;
            sum_p += sph.pressure[i];
            sum_xx += x * x;
            sum_xp += x * sph.pressure[i];
            n_mid += 1;
        }
        assert!(n_mid >= 100, "expected >= 100 interior fluid particles, got {n_mid}");
        let rel_l2 = (l2_err2 / l2_ref2).sqrt();
        let n_f = n_mid as f64;
        let dp_dx_meas = (n_f * sum_xp - sum_x * sum_p) / (n_f * sum_xx - sum_x * sum_x);
        let dp_dx_rel_err = (dp_dx_meas - dp_dx_exact).abs() / dp_dx_exact.abs();

        assert!(
            rel_l2 < 0.04,
            "Open-channel Poiseuille velocity L2 rel error {:.4} exceeded 4%",
            rel_l2
        );
        assert!(
            dp_dx_rel_err < 0.10,
            "Open-channel Poiseuille dp/dx = {:.2} Pa/m vs exact {:.2} Pa/m (rel err {:.4} > 10%)",
            dp_dx_meas,
            dp_dx_exact,
            dp_dx_rel_err
        );
    }
}
