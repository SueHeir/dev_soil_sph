//! # soil_sph_atom — per-particle SPH data and granular material table
//!
//! The dev_soil_sph physics tier's per-particle extension on the SOIL substrate, mirroring
//! the role `dirt_atom` plays for DEM. Provides:
//!
//! - [`SphAtom`] — the per-particle SPH column (smoothing length, density,
//!   pressure, deviatoric stress, and the per-step accumulators), registered via
//!   SOIL's `AtomData` derive. The `#[forward]`/`#[zero]` attributes encode the
//!   MPI halo-communication contract.
//! - [`SphMaterialTable`] — named granular materials, each a
//!   [`soil_sph_constitutive::MaterialParams`], loaded from `[[sph.materials]]`.
//! - [`SphAtomPlugin`] — registers the column + material table.
//!
//! Insertion (`[[particles.insert]]`) is handled by SOIL/`dirt_atom`-style code
//! and added in a later increment.
//!
//! ## TOML
//! ```toml
//! [[sph.materials]]
//! name = "glass"
//! mu_s = 0.38
//! mu_2 = 0.64
//! i0 = 0.28
//! rho_s = 2500.0
//! rho_c = 1500.0
//! bulk_modulus = 3.75e6
//! poisson = 0.3
//! d = 0.5e-3
//! ```

use grass_app::prelude::*;
use grass_scheduler::prelude::*;
use serde::Deserialize;
use soil_derive::AtomData;

use soil_core::{register_atom_data, Atom, AtomPlugin, Config, ScheduleSetupSet};

use soil_sph_constitutive::{ConstitutiveModel, MaterialParams, NewtonianFluidParams};

pub mod insert;
pub use insert::*;

// ── Per-particle SPH column ──────────────────────────────────────────────────

/// Per-particle SPH extension data.
///
/// Communication contract (the field attributes are load-bearing, not cosmetic):
/// - `#[forward]` — replicated owner→ghost each step; values a neighbor must read
///   (smoothing length, density, pressure, deviatoric stress, mass).
/// - `#[zero]` — reset each step; the per-step neighbor-sum accumulators.
/// - *(no attribute)* — migrates with the atom but never ghosts.
#[derive(AtomData)]
pub struct SphAtom {
    /// Smoothing length `h` (m). Neighbors need it to evaluate the kernel.
    #[forward]
    pub h: Vec<f64>,
    /// Density `ρ` (kg/m³) — persistent state (continuity-integrated), and read by
    /// neighbors in the momentum pass.
    #[forward]
    pub density: Vec<f64>,
    /// Pressure `p` (Pa) from the EOS. Read by neighbors in the momentum pass.
    #[forward]
    pub pressure: Vec<f64>,
    /// **Total** deviatoric stress for the momentum force = contact `s_contact` +
    /// KT viscous `2η_KT D'` (Pa, `[xx,yy,zz,xy,xz,yz]`). Read by neighbors.
    #[forward]
    pub dev_stress: Vec<[f64; 6]>,
    /// **Persistent** enduring-contact deviatoric `s_contact` — the hypoelastic
    /// return-map state (next step's `s_n`). Kept separate from `dev_stress` so the
    /// rate-dependent KT viscous stress never feeds back into the return map. Local
    /// (not forwarded; only the constitutive reads it, on owners).
    pub dev_stress_elastic: Vec<[f64; 6]>,
    /// Granular temperature `T = ⅓⟨δv²⟩` (m²/s²) — the collisional-branch state
    /// variable. Persistent; read by neighbors (for their `σ_KT` and the
    /// conduction Laplacian). Defaults to 0 → the collisional branch is off and
    /// behaviour reduces to the v0 contact model.
    #[forward]
    pub temperature: Vec<f64>,
    /// Velocity gradient `L = ∇v` (row-major `[f64; 9]`), accumulated in the
    /// density/velocity-gradient pass; reset each step.
    #[zero]
    pub velgrad: Vec<[f64; 9]>,
    /// `dρ/dt` from the continuity sum; reset each step.
    #[zero]
    pub drho_dt: Vec<f64>,
    /// `∇·(κ∇T)` — the granular-temperature conduction term, accumulated by the
    /// SPH-Laplacian gather pass; reset each step. (Its `dT/dt` contribution is
    /// `(2/3ρ)·∇·(κ∇T)`.)
    #[zero]
    pub lap_t: Vec<f64>,
    /// Rest mass (kg). Neighbors need it for kernel sums; base `Atom.mass` is not
    /// forward-communicated, so it is carried here as a `#[forward]` column.
    #[forward]
    pub particle_mass: Vec<f64>,
    /// Boundary flag: `0.0` = free fluid particle, `1.0` = static frozen
    /// boundary particle, `2.0` = driven or 6-DOF moving rigid boundary particle.
    /// Forwarded to ghosts so Adami extrapolation and momentum can distinguish
    /// fluid vs boundary neighbors.
    #[forward]
    pub is_boundary: Vec<f64>,
    /// Prescribed velocity for a boundary particle: `[0,0,0]` = static floor/wall;
    /// non-zero = a *driven rigid boundary* (e.g. a footpad penetrating at constant
    /// velocity) or a 6-DOF rigid body's per-particle velocity `V + ω × r`. Local
    /// (not forwarded; `Atom::vel` carries velocity to ghosts).
    pub boundary_vel: Vec<[f64; 3]>,
    /// Instantaneous acceleration `a_w` (m/s²) of a moving boundary particle
    /// (`[0,0,0]` for static or constant-velocity boundaries; `A + α × r + ω × (ω × r)`
    /// for 6-DOF rigid bodies). Used by Adami et al. (2012) Eq. (27) hydrostatic
    /// extrapolation `(g − a_w)·(x_w − x_f)`. Local (not forwarded).
    pub boundary_acc: Vec<[f64; 3]>,
    /// Rigid-body membership ID: `0.0` = not attached to a 6-DOF rigid body;
    /// `1.0, 2.0, ...` = 1-based ID into `SphRigidBodies`. Migrates with atoms.
    pub rigid_body_id: Vec<f64>,
    /// Fixed body-frame offset `r_body = R₀ᵀ (x₀ − X₀)` (m) of a rigid-body
    /// particle relative to its body's center of mass. Migrates with atoms.
    pub rigid_body_offset: Vec<[f64; 3]>,
    /// Adami boundary-extrapolation scratch: sum of kernel weights `Σ_f W_wf`
    /// from neighboring fluid particles; reset each step.
    #[zero]
    pub bnd_w_sum: Vec<f64>,
    /// Adami boundary-extrapolation scratch: numerator
    /// `Σ_f (p_f + ρ_f g·r_wf) W_wf`; reset each step.
    #[zero]
    pub bnd_p_num: Vec<f64>,
    /// Adami boundary-extrapolation scratch: mirrored deviatoric stress numerator
    /// `Σ_f s_f W_wf`; reset each step.
    #[zero]
    pub bnd_s_num: Vec<[f64; 6]>,
    /// Adami et al. (2012) Eq. (22) boundary-extrapolation scratch: fluid
    /// velocity numerator `Σ_f v_f W_wf` for no-slip dummy-velocity computation;
    /// reset each step.
    #[zero]
    pub bnd_v_num: Vec<[f64; 3]>,
    /// Boundary-extrapolation scratch: wall normal direction `Σ_f ∇W_wf`; reset each step.
    #[zero]
    pub bnd_n_num: Vec<[f64; 3]>,
    /// Wall friction coefficient `μ_w` of a boundary particle; `0.0` = as rough as the bed.
    #[forward]
    pub wall_friction: Vec<f64>,
    /// Unit wall normal of a boundary particle with `wall_friction > 0`, otherwise zero.
    #[forward]
    pub wall_normal: Vec<[f64; 3]>,
    /// Adami et al. (2012) Eq. (22) extrapolated no-slip dummy velocity
    /// `ṽ_w = 2 v_w − ⟨v_f⟩` for boundary particles, used by the Morris viscous
    /// force on fluid–boundary pairs. Forwarded to ghosts so multi-rank MPI
    /// fluid particles see identical no-slip wall velocities.
    #[forward]
    pub bnd_visc_vel: Vec<[f64; 3]>,
    /// Renormalized effective-density gradient `⟨∇ρ_eff⟩^L` (kg/m⁴) for Marrone
    /// et al. (2011) gradient-consistent δ-SPH density diffusion; forwarded to
    /// ghosts so fluid-fluid pairs cancel arbitrary linear pressure/density
    /// gradients (preserving sloped granular heaps where ∇p ≠ ρg).
    #[forward]
    pub grad_rho: Vec<[f64; 3]>,
    /// Double-buffer scratch for `grad_rho` written during `sph_density_velgrad`
    /// so neighbors read a consistent previous-step `grad_rho` across local and
    /// MPI ghost particles; copied into `grad_rho` in `sph_integrate_density`.
    #[zero]
    pub grad_rho_next: Vec<[f64; 3]>,
    /// Explicit interior-support flag for Marrone δ-SPH: `1.0` when the particle's
    /// Bonet–Lok matrix satisfies `det(B_i) > 0.75`, `0.0` at free surfaces or
    /// thin advancing toes. Forwarded to ghosts so fluid-fluid δ-SPH pairs gate
    /// on geometric support rather than `grad_rho != [0, 0, 0]`.
    #[forward]
    pub grad_rho_valid: Vec<f64>,
    /// Double-buffer scratch for `grad_rho_valid` written during
    /// `sph_density_velgrad` and committed in `sph_integrate_density`.
    #[zero]
    pub grad_rho_valid_next: Vec<f64>,
}

impl Default for SphAtom {
    fn default() -> Self {
        Self::new()
    }
}

impl SphAtom {
    /// An empty column with no particles; data is appended at insertion.
    pub fn new() -> Self {
        SphAtom {
            h: Vec::new(),
            density: Vec::new(),
            pressure: Vec::new(),
            dev_stress: Vec::new(),
            dev_stress_elastic: Vec::new(),
            temperature: Vec::new(),
            velgrad: Vec::new(),
            drho_dt: Vec::new(),
            lap_t: Vec::new(),
            particle_mass: Vec::new(),
            is_boundary: Vec::new(),
            boundary_vel: Vec::new(),
            boundary_acc: Vec::new(),
            rigid_body_id: Vec::new(),
            rigid_body_offset: Vec::new(),
            bnd_w_sum: Vec::new(),
            bnd_p_num: Vec::new(),
            bnd_s_num: Vec::new(),
            bnd_v_num: Vec::new(),
            bnd_n_num: Vec::new(),
            wall_friction: Vec::new(),
            wall_normal: Vec::new(),
            bnd_visc_vel: Vec::new(),
            grad_rho: Vec::new(),
            grad_rho_next: Vec::new(),
            grad_rho_valid: Vec::new(),
            grad_rho_valid_next: Vec::new(),
        }
    }
}

// ── Material table ───────────────────────────────────────────────────────────

/// A single granular material from `[[sph.materials]]`.
#[derive(Deserialize, Clone)]
#[serde(deny_unknown_fields)]
pub struct SphMaterialConfig {
    /// Material name, referenced by particle insert blocks.
    pub name: String,
    /// Static friction coefficient μ_s.
    pub mu_s: f64,
    /// Limiting friction coefficient μ_2.
    pub mu_2: f64,
    /// Inertial-number scale I_0.
    pub i0: f64,
    /// Solid-grain density ρ_s (kg/m³).
    pub rho_s: f64,
    /// Critical (close-packed) density ρ_c (kg/m³).
    pub rho_c: f64,
    /// Effective bulk modulus K (Pa) — weakly compressible.
    pub bulk_modulus: f64,
    /// Poisson ratio ν (used to derive the shear modulus G from K).
    pub poisson: f64,
    /// Grain diameter d (m).
    pub d: f64,
    /// Coefficient of restitution e (kinetic-theory branch); default 0.7.
    #[serde(default = "default_restitution")]
    pub restitution: f64,
}

fn default_restitution() -> f64 {
    0.7
}

impl SphMaterialConfig {
    /// Convert to the constitutive [`MaterialParams`], deriving `G` from `K, ν`.
    pub fn to_params(&self) -> MaterialParams {
        MaterialParams {
            mu_s: self.mu_s,
            mu_2: self.mu_2,
            i0: self.i0,
            rho_s: self.rho_s,
            rho_c: self.rho_c,
            k_bulk: self.bulk_modulus,
            g_shear: MaterialParams::shear_from_bulk_poisson(self.bulk_modulus, self.poisson),
            d: self.d,
            restitution: self.restitution,
        }
    }
}

/// A single lattice-fill insertion block from `[[sph.insert]]`.
#[derive(Deserialize, Clone)]
#[serde(deny_unknown_fields)]
pub struct SphInsertConfig {
    /// Material name (must match a `[[sph.materials]]` name).
    pub material: String,
    /// Lower corner of the fill block (m).
    pub region_min: [f64; 3],
    /// Upper corner of the fill block (m).
    pub region_max: [f64; 3],
    /// Lattice spacing Δ (m); particle volume is Δ³.
    pub spacing: f64,
    /// Initial velocity (m/s); defaults to zero.
    #[serde(default)]
    pub velocity: Option<[f64; 3]>,
    /// Initial (rest) density (kg/m³); defaults to the material's ρ_c.
    #[serde(default)]
    pub rest_density: Option<f64>,
    /// Smoothing length as a multiple of spacing, `h = h_factor · Δ`; default 1.3.
    #[serde(default)]
    pub h_factor: Option<f64>,
    /// If true, these are frozen boundary particles (fixed in place, support the
    /// fluid). Default false.
    #[serde(default)]
    pub frozen: Option<bool>,
    /// Initial granular temperature T (m²/s²); default 0 (collisional branch off).
    #[serde(default)]
    pub initial_temperature: Option<f64>,
    /// Prescribed velocity for a driven rigid boundary (requires `frozen = true`),
    /// e.g. a footpad penetrating at `[0, 0, -V]`. Default static (`[0,0,0]`).
    #[serde(default)]
    pub boundary_velocity: Option<[f64; 3]>,
    /// If true, initialize fluid particles with hydrostatic density and pressure
    /// `p(z) = ρ₀ g_mag (z_max − z)` (the physical pre-release state of a settled
    /// granular column before gate lift). Default false (uniform `rest_density`).
    #[serde(default)]
    pub hydrostatic_init: Option<bool>,
    /// Coulomb friction coefficient `μ_w > 0` of a frozen granular block, for walls smoother
    /// than the bed. Default: the wall is as rough as the bed and follows its μ(I) law.
    #[serde(default)]
    pub wall_friction: Option<f64>,
}

/// A single Newtonian weakly-compressible fluid from `[[sph.fluids]]`.
#[derive(Deserialize, Clone)]
#[serde(deny_unknown_fields)]
pub struct SphFluidConfig {
    /// Material name, referenced by particle insert blocks.
    pub name: String,
    /// Reference (rest) density `ρ_0` (kg/m³).
    pub rho_0: f64,
    /// Numerical reference sound speed `c_0` (m/s).
    pub c_0: f64,
    /// Tait polytropic exponent `γ`; default `7.0`.
    #[serde(default = "default_gamma")]
    pub gamma: f64,
    /// Dynamic shear viscosity `μ` (Pa·s).
    pub mu: f64,
    /// Marrone et al. (2011) δ-SPH density-diffusion coefficient `δ`; default `0.1`.
    #[serde(default = "default_delta_sph")]
    pub delta_sph: f64,
    /// Optional constant background pressure `p_b` (Pa); default `0.0`.
    #[serde(default)]
    pub p_background: f64,
    /// Clamp negative pressures to `0.0` (free-surface flows); default `true`.
    #[serde(default = "default_true")]
    pub clamp_negative_pressure: bool,
    /// Apply Morris viscous shear on fluid–boundary pairs with Adami no-slip
    /// velocity extrapolation; default `false` (free-slip walls).
    #[serde(default)]
    pub no_slip_walls: bool,
}

fn default_gamma() -> f64 {
    7.0
}

fn default_delta_sph() -> f64 {
    0.1
}

fn default_true() -> bool {
    true
}

impl SphFluidConfig {
    /// Convert to the constitutive [`NewtonianFluidParams`].
    pub fn to_params(&self) -> NewtonianFluidParams {
        NewtonianFluidParams {
            rho_0: self.rho_0,
            c_0: self.c_0,
            gamma: self.gamma,
            mu: self.mu,
            delta_sph: self.delta_sph,
            p_background: self.p_background,
            clamp_negative_pressure: self.clamp_negative_pressure,
            no_slip_walls: self.no_slip_walls,
        }
    }
}

/// The `[sph]` config section.
#[derive(Deserialize, Clone, Default)]
#[serde(deny_unknown_fields)]
pub struct SphConfig {
    /// Granular material definitions.
    #[serde(default)]
    pub materials: Option<Vec<SphMaterialConfig>>,
    /// Newtonian weakly-compressible fluid definitions.
    #[serde(default)]
    pub fluids: Option<Vec<SphFluidConfig>>,
    /// Particle insertion blocks.
    #[serde(default)]
    pub insert: Option<Vec<SphInsertConfig>>,
}

/// Named SPH materials (granular or Newtonian fluid), each resolved to a
/// constitutive model.
///
/// Type index `i` (the SOIL `Atom::atom_type`) maps to `models[i]` / `names[i]`.
/// `params[i]` is kept synchronized for backward compatibility with granular
/// callers.
#[derive(Default)]
pub struct SphMaterialTable {
    /// Material names, in type-index order.
    pub names: Vec<String>,
    /// Granular constitutive parameters, in type-index order (for Newtonian
    /// entries, carries a compatible placeholder with `rho_c = rho_0` and
    /// `k_bulk = rho_0 c_0²`).
    pub params: Vec<MaterialParams>,
    /// Authoritative constitutive model per material type index.
    pub models: Vec<ConstitutiveModel>,
}

impl SphMaterialTable {
    /// An empty table.
    pub fn new() -> Self {
        Self::default()
    }

    /// Append a granular material; returns its type index.
    pub fn add(&mut self, name: &str, params: MaterialParams) -> usize {
        let idx = self.names.len();
        self.names.push(name.to_string());
        self.params.push(params);
        self.models.push(ConstitutiveModel::Granular(params));
        idx
    }

    /// Append a Newtonian weakly-compressible fluid; returns its type index.
    pub fn add_newtonian(&mut self, name: &str, fluid: NewtonianFluidParams) -> usize {
        let idx = self.names.len();
        self.names.push(name.to_string());
        self.params.push(MaterialParams {
            mu_s: 0.0,
            mu_2: 0.0,
            i0: 0.0,
            rho_s: fluid.rho_0,
            rho_c: fluid.rho_0,
            k_bulk: fluid.rho_0 * fluid.c_0 * fluid.c_0,
            g_shear: 0.0,
            d: 0.0,
            restitution: 1.0,
        });
        self.models.push(ConstitutiveModel::Newtonian(fluid));
        idx
    }

    /// Authoritative constitutive model for type index `idx`.
    #[inline]
    pub fn model(&self, idx: usize) -> &ConstitutiveModel {
        &self.models[idx]
    }

    /// Look up a material's type index by name.
    pub fn index_of(&self, name: &str) -> Option<usize> {
        self.names.iter().position(|n| n == name)
    }
}

// ── Plugin ───────────────────────────────────────────────────────────────────

/// Registers the [`SphAtom`] column and the [`SphMaterialTable`] from
/// `[[sph.materials]]`.
pub struct SphAtomPlugin;

impl Plugin for SphAtomPlugin {
    fn provides(&self) -> Vec<&str> {
        vec!["sph_particles"]
    }

    fn default_config(&self) -> Option<&str> {
        Some(
            r#"# Granular material definitions for dev_soil_sph (SPH) particles
[[sph.materials]]
name = "glass"
mu_s = 0.38
mu_2 = 0.64
i0 = 0.28
rho_s = 2500.0
rho_c = 1500.0
bulk_modulus = 3.75e6
poisson = 0.3
d = 0.5e-3"#,
        )
    }

    fn build(&self, app: &mut App) {
        app.add_plugins(AtomPlugin);

        register_atom_data!(app, SphAtom::new());

        let cfg = Config::load::<SphConfig>(app, "sph");

        let mut table = SphMaterialTable::new();
        if let Some(ref materials) = cfg.materials {
            for mat in materials {
                table.add(&mat.name, mat.to_params());
            }
        }
        if let Some(ref fluids) = cfg.fluids {
            for fl in fluids {
                table.add_newtonian(&fl.name, fl.to_params());
            }
        }
        app.add_resource(table);

        app.add_setup_system(set_mud_ntypes, ScheduleSetupSet::Setup);
    }
}

/// Setup system: set `Atom::ntypes` from the number of registered materials.
fn set_mud_ntypes(mut atoms: ResMut<Atom>, table: Res<SphMaterialTable>) {
    if !table.names.is_empty() {
        atoms.ntypes = table.names.len();
    }
}

// ── Tests ────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_column_is_empty() {
        let a = SphAtom::new();
        assert_eq!(a.h.len(), 0);
        assert_eq!(a.dev_stress.len(), 0);
    }

    #[test]
    fn material_config_to_params_derives_shear() {
        let cfg = SphMaterialConfig {
            name: "glass".into(),
            mu_s: 0.38,
            mu_2: 0.64,
            i0: 0.28,
            rho_s: 2500.0,
            rho_c: 1500.0,
            bulk_modulus: 3.75e6,
            poisson: 0.3,
            d: 0.5e-3,
            restitution: 0.7,
        };
        let p = cfg.to_params();
        assert_eq!(p.mu_s, 0.38);
        assert_eq!(p.k_bulk, 3.75e6);
        // G = 3(1−2ν)/(2(1+ν)) K = (1.2/2.6)·K
        let expect_g = (1.2 / 2.6) * 3.75e6;
        assert!((p.g_shear - expect_g).abs() < 1.0);
    }

    #[test]
    fn material_table_index_lookup() {
        let mut t = SphMaterialTable::new();
        let i = t.add("glass", MaterialParams::glass_beads_v0());
        assert_eq!(i, 0);
        assert_eq!(t.index_of("glass"), Some(0));
        assert_eq!(t.index_of("steel"), None);
    }
}
