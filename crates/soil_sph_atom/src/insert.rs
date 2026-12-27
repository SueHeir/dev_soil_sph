//! Particle insertion for dev_soil_sph — regular-lattice block fill.
//!
//! SPH wants an *ordered* initial packing (not the random placement DEM uses), so
//! each `[[sph.insert]]` block fills its region on a regular cubic lattice of the
//! given spacing. Per-particle mass is `ρ₀ · Δ³` (the lattice cell volume) and the
//! neighbor `cutoff_radius` is set to the kernel support `2h`.

use grass_app::prelude::*;
use grass_scheduler::prelude::*;

use soil_core::{Atom, AtomDataRegistry, Domain, ParticleStore, ScheduleSetupSet};

use soil_sph_constitutive::{
    tait_dp_drho, tait_hydrostatic_density, tait_pressure, ConstitutiveModel,
};

use crate::{SphAtom, SphConfig, SphInsertConfig, SphMaterialTable};

/// Inserts the `[[sph.insert]]` particles once, in the setup of the first `[[run]]` stage.
pub struct SphAtomInsertPlugin;

impl Plugin for SphAtomInsertPlugin {
    fn build(&self, app: &mut App) {
        // Run after domain decomposition so each rank's subdomain bounds exist.
        app.add_setup_system(
            sph_insert_atoms
                .after("domain_read_input")
                .run_if(first_stage_only()),
            ScheduleSetupSet::Setup,
        );
    }
}

/// Fraction of a layer by which an extent may miss a whole layer count through round-off.
const LAYER_ROUND_OFF: f64 = 1.0e-6;

/// Extent of `[min, max]` in layers, exact when it is a whole number up to round-off.
fn layers_in(min: f64, max: f64, spacing: f64) -> f64 {
    let layers = (max - min) / spacing;
    let whole = layers.round();
    if (layers - whole).abs() <= LAYER_ROUND_OFF {
        whole
    } else {
        layers
    }
}

/// Lattice coordinates along one axis: cell-centered points spaced by `spacing`
/// within `[min, max]`. A too-thin axis (extent < spacing) gets a single centered
/// layer, so quasi-2D slabs work.
fn lattice_axis(min: f64, max: f64, spacing: f64) -> Vec<f64> {
    let n = layers_in(min, max, spacing).floor() as i64;
    if n < 1 {
        vec![0.5 * (min + max)]
    } else {
        (0..n).map(|k| min + (k as f64 + 0.5) * spacing).collect()
    }
}

/// Warning for each axis on which a wall, or a block along a periodic axis, leaves part of a
/// layer empty.
fn partial_layer_warnings(ins: &SphInsertConfig, periodic: [bool; 3]) -> Vec<String> {
    let frozen = ins.frozen.unwrap_or(false);
    let mut warnings = Vec::new();
    for d in 0..3 {
        let layers = layers_in(ins.region_min[d], ins.region_max[d], ins.spacing);
        let gap = layers.fract();
        if layers > 1.0 && gap > 0.01 && (frozen || periodic[d]) {
            warnings.push(format!(
                "WARNING: a [[sph.insert]] block of '{}'{} is {layers:.2} layers long along {}; \
                 only {} fit, so {:.2e} m at its upper side stay empty. Use a whole multiple of \
                 the spacing to avoid the gap.",
                ins.material,
                if frozen { " (frozen)" } else { "" },
                ["x", "y", "z"][d],
                layers.floor(),
                gap * ins.spacing,
            ));
        }
    }
    warnings
}

/// Half-open subdomain ownership `[low, high)` per axis (matches `exchange()`).
fn owns_position(domain: &Domain, pos: &[f64; 3]) -> bool {
    (0..3).all(|d| pos[d] >= domain.sub_domain_low[d] && pos[d] < domain.sub_domain_high[d])
}

/// Append one SPH particle to the shared `Atom` arrays and the `SphAtom` column
/// through SOIL's transactional [`ParticleStore`] facade, keeping every column
/// length-synchronized.
#[allow(clippy::too_many_arguments)]
fn insert_particle(
    atom: &mut Atom,
    registry: &AtomDataRegistry,
    global_natoms: u64,
    pos: [f64; 3],
    vel: [f64; 3],
    mass: f64,
    density: f64,
    pressure0: f64,
    temperature0: f64,
    h: f64,
    is_boundary: f64,
    boundary_vel: [f64; 3],
    wall_friction: f64,
    mat_idx: u32,
    tag: u32,
) {
    ParticleStore::new(atom, registry)
        .push_default_local(global_natoms)
        .expect("registered SPH rows must accept transactional insertion");
    let i = atom.len() - 1;
    atom.tag[i] = tag;
    atom.origin_index[i] = 0;
    // Neighbor pair cutoff is (r_i + r_j)·skin; with uniform h this gives the
    // kernel support 2h when cutoff_radius = h.
    atom.cutoff_radius[i] = h;
    atom.image[i] = [0, 0, 0];
    atom.is_ghost[i] = false;
    atom.pos[i] = pos;
    atom.vel[i] = vel;
    atom.force[i] = [0.0; 3];
    atom.mass[i] = mass;
    atom.inv_mass[i] = 1.0 / mass;
    atom.atom_type[i] = mat_idx;

    let mut sph = registry.expect_mut::<SphAtom>("insert_particle");
    sph.h[i] = h;
    sph.density[i] = density;
    sph.pressure[i] = pressure0;
    sph.dev_stress[i] = [0.0; 6];
    sph.dev_stress_elastic[i] = [0.0; 6];
    sph.temperature[i] = temperature0;
    sph.velgrad[i] = [0.0; 9];
    sph.drho_dt[i] = 0.0;
    sph.lap_t[i] = 0.0;
    sph.particle_mass[i] = mass;
    sph.is_boundary[i] = is_boundary;
    sph.boundary_vel[i] = boundary_vel;
    sph.boundary_acc[i] = [0.0; 3];
    sph.rigid_body_id[i] = 0.0;
    sph.rigid_body_offset[i] = [0.0; 3];
    sph.bnd_w_sum[i] = 0.0;
    sph.bnd_p_num[i] = 0.0;
    sph.bnd_v_num[i] = [0.0; 3];
    sph.bnd_n_num[i] = [0.0; 3];
    sph.wall_friction[i] = wall_friction;
    sph.wall_normal[i] = [0.0; 3];
    sph.bnd_visc_vel[i] = boundary_vel;
    sph.grad_rho[i] = [0.0; 3];
    sph.grad_rho_next[i] = [0.0; 3];
    sph.grad_rho_valid[i] = 0.0;
    sph.grad_rho_valid_next[i] = 0.0;
}

/// Setup system: fill each `[[sph.insert]]` block with a lattice of particles.
pub fn sph_insert_atoms(
    domain: Res<Domain>,
    mut atom: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    table: Res<SphMaterialTable>,
    cfg: Res<SphConfig>,
) {
    let inserts = match &cfg.insert {
        Some(v) if !v.is_empty() => v,
        _ => return,
    };

    // Precompute the global count across all insert blocks so every rank records
    // the exact authoritative `natoms` and assigns identical global tags
    // regardless of MPI domain decomposition.
    let warns = owns_position(&domain, &domain.boundaries_low);
    let mut total_points: u64 = 0;
    for ins in inserts {
        if warns {
            for warning in partial_layer_warnings(ins, domain.periodic_flags()) {
                eprintln!("{warning}");
            }
        }
        let nx = lattice_axis(ins.region_min[0], ins.region_max[0], ins.spacing).len() as u64;
        let ny = lattice_axis(ins.region_min[1], ins.region_max[1], ins.spacing).len() as u64;
        let nz = lattice_axis(ins.region_min[2], ins.region_max[2], ins.spacing).len() as u64;
        total_points += nx * ny * nz;
    }
    let global_natoms = atom
        .natoms()
        .checked_add(total_points)
        .expect("global particle count overflow during SPH insertion");
    let mut tag = atom.natoms() as u32;

    for ins in inserts {
        let mat_idx = table.index_of(&ins.material).unwrap_or_else(|| {
            eprintln!(
                "ERROR: unknown material '{}' in [[sph.insert]]. Available: {:?}",
                ins.material, table.names
            );
            std::process::exit(1);
        });
        let model = *table.model(mat_idx);
        let rho0 = ins.rest_density.unwrap_or_else(|| model.ref_density());
        let p0 = model.eos_pressure(rho0);
        let h = ins.h_factor.unwrap_or(1.3) * ins.spacing;
        let mass = rho0 * ins.spacing.powi(3);
        let vel = ins.velocity.unwrap_or([0.0, 0.0, 0.0]);
        let t0 = ins.initial_temperature.unwrap_or(0.0);
        let bvel = ins.boundary_velocity.unwrap_or([0.0, 0.0, 0.0]);
        let driven = bvel[0] != 0.0 || bvel[1] != 0.0 || bvel[2] != 0.0;
        let is_boundary = if ins.frozen.unwrap_or(false) {
            if driven { 2.0 } else { 1.0 }
        } else {
            0.0
        };

        let wall_friction = ins.wall_friction.unwrap_or(0.0);
        if let Some(mu_w) = ins.wall_friction {
            let granular = matches!(model, ConstitutiveModel::Granular(_));
            if !(mu_w > 0.0 && mu_w.is_finite() && granular && is_boundary > 0.5) {
                eprintln!(
                    "ERROR: wall_friction = {mu_w} in [[sph.insert]] must be positive, on a \
                     block with frozen = true and a granular material."
                );
                std::process::exit(1);
            }
        }

        let xs = lattice_axis(ins.region_min[0], ins.region_max[0], ins.spacing);
        let ys = lattice_axis(ins.region_min[1], ins.region_max[1], ins.spacing);
        let zs = lattice_axis(ins.region_min[2], ins.region_max[2], ins.spacing);
        let hydro = ins.hydrostatic_init.unwrap_or(false) && is_boundary <= 0.5;
        let z_top = ins.region_max[2];
        const G_STD: f64 = 9.81;

        for &x in &xs {
            for &y in &ys {
                for &z in &zs {
                    tag += 1;
                    let pos = [x, y, z];
                    if owns_position(&domain, &pos) {
                        let (rho_i, p_i, s_i, grad_rho_i) = if hydro {
                            let depth = (z_top - z).max(0.0);
                            match model {
                                ConstitutiveModel::Granular(params) => {
                                    // At-rest lateral earth-pressure coefficient K_0 (elastic
                                    // ν/(1-ν) clamped to the Drucker-Prager static yield cone
                                    // √3(1-K_0)/(1+2K_0) ≤ μ_s).
                                    let nu = (3.0 * params.k_bulk - 2.0 * params.g_shear)
                                        / (2.0 * (3.0 * params.k_bulk + params.g_shear));
                                    let k0_el = (nu / (1.0 - nu)).clamp(0.0, 1.0);
                                    let sqrt3 = 3.0_f64.sqrt();
                                    let k0_yield = ((sqrt3 - params.mu_s)
                                        / (sqrt3 + 2.0 * params.mu_s))
                                        .clamp(0.0, 1.0);
                                    let k0 = k0_el.max(k0_yield);
                                    let sig_v = rho0 * G_STD * depth;
                                    let p_h = (1.0 + 2.0 * k0) / 3.0 * sig_v;
                                    let s_h = (1.0 - k0) / 3.0 * sig_v;
                                    let rho_h = params.rho_c * (1.0 + p_h / params.k_bulk);
                                    let dp_dz = -(1.0 + 2.0 * k0) / 3.0 * rho0 * G_STD;
                                    (
                                        rho_h,
                                        p_h,
                                        [s_h, s_h, -2.0 * s_h, 0.0, 0.0, 0.0],
                                        [0.0, 0.0, dp_dz * params.rho_c / params.k_bulk],
                                    )
                                }
                                ConstitutiveModel::Newtonian(fluid) => {
                                    let rho_h = tait_hydrostatic_density(depth, G_STD, &fluid);
                                    let p_h = tait_pressure(rho_h, &fluid);
                                    let dp_dz = -rho_h * G_STD;
                                    let drho_dz = dp_dz / tait_dp_drho(rho_h, &fluid);
                                    (rho_h, p_h, [0.0; 6], [0.0, 0.0, drho_dz])
                                }
                            }
                        } else {
                            (rho0, p0, [0.0; 6], [0.0; 3])
                        };
                        insert_particle(
                            &mut atom,
                            &registry,
                            global_natoms,
                            pos,
                            vel,
                            mass,
                            rho_i,
                            p_i,
                            t0,
                            h,
                            is_boundary,
                            bvel,
                            wall_friction,
                            mat_idx as u32,
                            tag,
                        );
                        if hydro {
                            let idx = atom.len() - 1;
                            let mut sph = registry.expect_mut::<SphAtom>("hydrostatic_init");
                            sph.dev_stress[idx] = s_i;
                            sph.dev_stress_elastic[idx] = s_i;
                            sph.grad_rho[idx] = grad_rho_i;
                        }
                    }
                }
            }
        }
    }

    println!("dev_soil_sph: inserted {} local particles", atom.nlocal());
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lattice_axis_cell_centered() {
        let xs = lattice_axis(0.0, 1.0, 0.25);
        assert_eq!(xs.len(), 4);
        assert!((xs[0] - 0.125).abs() < 1e-12);
        assert!((xs[3] - 0.875).abs() < 1e-12);
    }

    #[test]
    fn whole_multiples_give_every_layer() {
        // Region bounds as a config file states them: decimals, or a computed sum.
        let decimal = |x: f64| format!("{x:.10}").parse::<f64>().unwrap();
        for spacing in [0.001, 0.0025, 0.005, 0.00625, 0.0125, 0.025, 0.05, 0.1, 1.0 / 60.0] {
            for min in [-0.5125, -0.4125, -0.05, 0.0, 0.03, 0.1, 0.6, 7.0] {
                for n in 1..=120 {
                    let max = min + n as f64 * spacing;
                    for max in [max, decimal(max), max.next_down(), max.next_up()] {
                        let layers = lattice_axis(min, max, spacing);
                        assert_eq!(layers.len(), n, "[{min}, {max}] at spacing {spacing}");
                        assert!((layers[0] - min - 0.5 * spacing).abs() < 1e-12);
                        assert!((max - layers[n - 1] - 0.5 * spacing).abs() < 1e-9);
                    }
                }
            }
        }
    }

    #[test]
    fn partial_layers_are_still_left_out() {
        for (min, max, spacing, layers) in [
            (-0.015, 0.0, 0.0033, 4),    // 4.55
            (-0.16, 0.16, 0.003, 106),   // 106.67
            (0.6635, 0.8246, 0.0275, 5), // 5.86
            (0.0, 0.2999, 0.1, 2),       // 2.999
            (0.0, 0.30001, 0.1, 3),
        ] {
            assert_eq!(lattice_axis(min, max, spacing).len(), layers);
        }
    }

    #[test]
    fn partial_walls_and_periodic_blocks_are_reported() {
        let block = |frozen: bool| SphInsertConfig {
            material: "sand".into(),
            region_min: [-0.13, 0.0, -0.0165],
            region_max: [0.13, 0.015, 0.0],
            spacing: 0.0033,
            velocity: None,
            rest_density: None,
            h_factor: None,
            frozen: Some(frozen),
            initial_temperature: None,
            boundary_velocity: None,
            hydrostatic_init: None,
            wall_friction: None,
        };
        let wall = partial_layer_warnings(&block(true), [false, true, false]);
        assert_eq!(wall.len(), 2, "{wall:?}");
        assert!(wall[1].contains("4.55 layers long along y; only 4 fit, so 1.80e-3 m"));
        let bed = partial_layer_warnings(&block(false), [false, true, false]);
        assert_eq!(bed.len(), 1, "{bed:?}");
        assert!(partial_layer_warnings(&block(false), [false; 3]).is_empty());
    }

    #[test]
    fn lattice_axis_thin_slab_single_layer() {
        let ys = lattice_axis(0.0, 0.1, 0.25); // extent < spacing
        assert_eq!(ys.len(), 1);
        assert!((ys[0] - 0.05).abs() < 1e-12);
    }
}
