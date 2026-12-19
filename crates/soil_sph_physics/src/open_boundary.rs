//! # Tafuni et al. (2018) Open Inlet/Outlet Buffer Zones for `soil_sph_physics`
//!
//! Implements the DualSPHysics-parity open-boundary algorithm of Tafuni,
//! Domínguez, Vacondio & Crespo (2018), *Comput. Methods Appl. Mech. Engrg.*
//! **342**:604–624, on the SOIL/GRASS particle substrate with 1/2/4-rank MPI
//! domain-decomposition invariance.
//!
//! ## Algorithm overview
//!
//! Each open boundary ([`OpenBoundaryZone`]) is an interface plane
//! `(plane_origin, normal)` with unit normal `normal` pointing **from the
//! buffer zone INTO the fluid domain**, backed by a buffer region of thickness
//! `L_buf = n_layers · Δ` occupying signed distances `s = (x − x₀)·n ∈ [−L_buf, 0]`:
//!
//! 1. **Ghost-node 1st-order consistent MLS interpolation**
//!    ([`sph_open_boundary_interpolate`], `PreForce`):
//!    For each buffer particle `b` at `x_b`, reflect across the interface plane
//!    into the interior fluid domain to its ghost node
//!    `x_g = x_b − 2 s_b n`. Solve the dimensionless 4×4 Moving Least Squares
//!    (MLS) linear system over interior fluid particles within `2h` of `x_g`
//!    (using Neumaier compensated summation for MPI order invariance, with
//!    automatic degenerate-axis decoupling for thin 2-D slabs and Shepard
//!    fallback near corners) to obtain `(f_g, ∇f_g)` and extrapolate back to
//!    `x_b`: `f_b = f_g + (x_b − x_g) · ∇f_g` (Tafuni et al. 2018 Eqs. 6–11).
//!    Velocity and pressure can independently be prescribed or extrapolated;
//!    buffer density is inverted from the EOS (`ρ_b = ρ_EOS⁻¹(p_b)`).
//! 2. **Dynamic particle promotion / spawning (Inlet) and demotion / removal
//!    (Outlet)** ([`sph_open_boundary_check_rebuild`] at `PostInitialIntegration`
//!    and [`sph_open_boundary_manage`] at `PreExchange`):
//!    - When an **inlet** buffer particle crosses `s > 0`, it is promoted to a
//!      free fluid particle (`open_boundary_id = 0.0`) and a replacement buffer
//!      particle is spawned at `x_new = x_b − L_buf n` via SOIL's transactional
//!      [`ParticleStore::push_default_local`].
//!    - When a free fluid particle crosses `s ≤ 0` into an **outlet** aperture,
//!      it becomes an outlet buffer particle (`open_boundary_id = zone.id`);
//!      when it exits `s < −L_buf`, it is removed via
//!      [`ParticleStore::swap_remove`].
//!    - Any structural spawn or removal triggers a collective
//!      `CommState::FullRebuild` across all MPI ranks before
//!      `remove_ghost_atoms` so `atoms.nghost() == 0` is guaranteed, updates
//!      `global_natoms` identically on all ranks, and lets SOIL's `exchange`
//!      migrate any spawned particle to its owning subdomain.
//! 3. **Buffer kinematics** ([`sph_open_boundary_kinematics`], `PostForce`):
//!    Zeroes forces on buffer particles so Velocity Verlet advects them cleanly
//!    at their prescribed or ghost-interpolated velocities while they provide
//!    full kernel support (pressure + Morris viscosity) to adjacent fluid
//!    particles.

use grass_app::prelude::*;
use grass_scheduler::prelude::*;
use serde::Deserialize;

use soil_core::{
    Atom, AtomDataRegistry, CommResource, CommState, Config, ParticleSimScheduleSet, ParticleStore,
    ScheduleSetupSet, DECIDE_REBUILD, SHRINK_WRAP,
};
use soil_sph_atom::{SphAtom, SphMaterialTable};
use soil_sph_constitutive::ConstitutiveModel;

use crate::{is_open_boundary, is_rigid_boundary, neumaier_add, KERNEL};

// ── Public types ─────────────────────────────────────────────────────────────

/// Kind of open-boundary buffer zone.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum OpenBoundaryKind {
    /// Fluid enters the domain across the interface plane along `+normal`.
    /// Buffer particles crossing `s > 0` become free fluid particles and a
    /// replacement buffer particle is spawned at `x − thickness · normal`.
    Inlet,
    /// Fluid exits the domain across the interface plane along `−normal`.
    /// Free fluid particles crossing `s ≤ 0` inside the aperture become outlet
    /// buffer particles, and buffer particles crossing `s < −thickness` are
    /// removed from the simulation.
    Outlet,
}

/// Velocity boundary condition for an [`OpenBoundaryZone`].
#[derive(Clone, Debug, PartialEq)]
pub enum VelocityBc {
    /// Prescribed uniform velocity `[vx, vy, vz]` (m/s).
    Uniform([f64; 3]),
    /// Prescribed parabolic channel Poiseuille velocity profile along `flow_dir`
    /// as a function of `pos[profile_axis] ∈ [axis_min, axis_max]`:
    /// `v(ξ) = 4 v_max η (1 − η)`, `η = (ξ − axis_min) / (axis_max − axis_min)`.
    Parabolic {
        /// Centerline maximum velocity (m/s).
        v_max: f64,
        /// Unit flow direction vector (typically `+normal`).
        flow_dir: [f64; 3],
        /// Coordinate axis (`0 = x`, `1 = y`, `2 = z`) across the channel height.
        profile_axis: usize,
        /// Lower wall coordinate along `profile_axis` (m).
        axis_min: f64,
        /// Upper wall coordinate along `profile_axis` (m).
        axis_max: f64,
    },
    /// Tafuni et al. (2018) ghost-node 1st-order MLS velocity extrapolation from
    /// interior fluid particles.
    Extrapolated {
        /// Fallback velocity (m/s) when the ghost node has no fluid neighbors.
        fallback: [f64; 3],
        /// If `true`, use the 1st-order MLS intercept `v_g` without the
        /// `(x_b − x_g) · ∇v_g` Taylor slope (zero-gradient Neumann outlet).
        zero_gradient: bool,
    },
}

/// Pressure (and inverse-EOS density) boundary condition for an [`OpenBoundaryZone`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PressureBc {
    /// Prescribed constant pressure `p_0` (Pa), with `ρ_b = ρ_EOS⁻¹(p_0)`.
    Constant(f64),
    /// Tafuni et al. (2018) ghost-node 1st-order MLS pressure extrapolation from
    /// interior fluid particles, with `ρ_b = ρ_EOS⁻¹(p_b)`.
    Extrapolated {
        /// Fallback pressure (Pa) when the ghost node has no fluid neighbors.
        fallback: f64,
        /// If `true`, omit the `(x_b − x_g) · ∇p_g` Taylor slope.
        zero_gradient: bool,
    },
}

/// Definition and live counters of a single Tafuni et al. (2018) open-boundary
/// buffer zone.
#[derive(Clone, Debug)]
pub struct OpenBoundaryZone {
    /// 1-based zone ID (assigned by [`SphOpenBoundaries::add`]).
    pub id: u32,
    /// Human-readable name (e.g. `"inlet"`, `"outlet"`).
    pub name: String,
    /// Inlet or Outlet.
    pub kind: OpenBoundaryKind,
    /// A point on the interface plane between buffer and fluid domain (m).
    pub plane_origin: [f64; 3],
    /// Unit normal pointing **from the buffer INTO the fluid domain**.
    pub normal: [f64; 3],
    /// Buffer thickness `L_buf = n_layers · Δ` (m); buffer occupies `s ∈ [−L_buf, 0]`.
    pub thickness: f64,
    /// Lattice spacing `Δ` (m).
    pub spacing: f64,
    /// Lower transverse aperture bounds `[x_min, y_min, z_min]` (m).
    /// Use `f64::NEG_INFINITY` for unconstrained axes.
    pub aperture_min: [f64; 3],
    /// Upper transverse aperture bounds `[x_max, y_max, z_max]` (m).
    /// Use `f64::INFINITY` for unconstrained axes.
    pub aperture_max: [f64; 3],
    /// Velocity boundary condition.
    pub velocity_bc: VelocityBc,
    /// Pressure boundary condition.
    pub pressure_bc: PressureBc,
    /// Material type index into [`SphMaterialTable`].
    pub material_idx: usize,
    /// Cumulative global count of particles spawned at this zone (inlets).
    pub total_spawned: u64,
    /// Cumulative global count of particles removed at this zone (outlets).
    pub total_removed: u64,
}

impl OpenBoundaryZone {
    /// Signed perpendicular distance from the interface plane into the fluid:
    /// `s > 0` inside the fluid domain, `s ∈ [−thickness, 0]` inside the buffer.
    #[inline]
    pub fn signed_distance(&self, pos: [f64; 3]) -> f64 {
        (pos[0] - self.plane_origin[0]) * self.normal[0]
            + (pos[1] - self.plane_origin[1]) * self.normal[1]
            + (pos[2] - self.plane_origin[2]) * self.normal[2]
    }

    /// True if `pos` lies inside the zone's transverse aperture bounds.
    #[inline]
    pub fn in_aperture(&self, pos: [f64; 3]) -> bool {
        pos[0] >= self.aperture_min[0]
            && pos[0] <= self.aperture_max[0]
            && pos[1] >= self.aperture_min[1]
            && pos[1] <= self.aperture_max[1]
            && pos[2] >= self.aperture_min[2]
            && pos[2] <= self.aperture_max[2]
    }

    /// Mirror position `x_g = x_b − 2 s_b n` across the interface plane into the
    /// fluid domain (Tafuni et al. 2018 Fig. 2).
    #[inline]
    pub fn ghost_node(&self, pos: [f64; 3]) -> [f64; 3] {
        let s = self.signed_distance(pos);
        [
            pos[0] - 2.0 * s * self.normal[0],
            pos[1] - 2.0 * s * self.normal[1],
            pos[2] - 2.0 * s * self.normal[2],
        ]
    }

    /// Evaluate the prescribed velocity at `pos` (returns `None` for
    /// [`VelocityBc::Extrapolated`]).
    #[inline]
    pub fn prescribed_velocity(&self, pos: [f64; 3]) -> Option<[f64; 3]> {
        match &self.velocity_bc {
            VelocityBc::Uniform(v) => Some(*v),
            VelocityBc::Parabolic {
                v_max,
                flow_dir,
                profile_axis,
                axis_min,
                axis_max,
            } => {
                let h = axis_max - axis_min;
                let eta = if h > 0.0 {
                    ((pos[*profile_axis] - axis_min) / h).clamp(0.0, 1.0)
                } else {
                    0.5
                };
                let speed = 4.0 * v_max * eta * (1.0 - eta);
                Some([
                    speed * flow_dir[0],
                    speed * flow_dir[1],
                    speed * flow_dir[2],
                ])
            }
            VelocityBc::Extrapolated { .. } => None,
        }
    }

    /// Fallback / initial velocity for a newly spawned or untagged buffer particle.
    #[inline]
    pub fn initial_velocity(&self, pos: [f64; 3]) -> [f64; 3] {
        match self.prescribed_velocity(pos) {
            Some(v) => v,
            None => match self.velocity_bc {
                VelocityBc::Extrapolated { fallback, .. } => fallback,
                _ => [0.0; 3],
            },
        }
    }

    /// Fallback / initial pressure for a newly spawned or untagged buffer particle.
    #[inline]
    pub fn initial_pressure(&self) -> f64 {
        match self.pressure_bc {
            PressureBc::Constant(p) => p,
            PressureBc::Extrapolated { fallback, .. } => fallback,
        }
    }

    /// True if either velocity or pressure requires Tafuni ghost-node interpolation.
    #[inline]
    pub fn needs_interpolation(&self) -> bool {
        matches!(self.velocity_bc, VelocityBc::Extrapolated { .. })
            || matches!(self.pressure_bc, PressureBc::Extrapolated { .. })
    }
}

/// Normalize a 3-vector to unit length; panics on zero vector.
#[inline]
fn normalize3(v: [f64; 3]) -> [f64; 3] {
    let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    assert!(n > 0.0 && n.is_finite(), "open boundary normal must be non-zero");
    [v[0] / n, v[1] / n, v[2] / n]
}

// ── Resource ─────────────────────────────────────────────────────────────────

/// Resource holding all active Tafuni et al. (2018) open-boundary buffer zones
/// plus reusable scratch buffers for allocation-free ghost-node spatial lookup.
#[derive(Default)]
pub struct SphOpenBoundaries {
    /// Registered open-boundary zones (IDs `1..=zones.len()`).
    pub zones: Vec<OpenBoundaryZone>,
    /// Next base tag for globally unique deterministic particle spawning.
    next_tag_base: u32,
    /// Set in `PostInitialIntegration` when any MPI rank needs a spawn or
    /// removal this step (so `PreExchange` executes the structural update).
    pending_structural: bool,
    /// Persistent scratch: indices of interior fluid particles near a zone's
    /// ghost-node strip.
    strip_indices: Vec<usize>,
    /// Persistent scratch: 1D transverse bin heads / linked list for O(1)
    /// ghost-node neighbor lookup.
    bin_head: Vec<i32>,
    bin_next: Vec<i32>,
}

impl SphOpenBoundaries {
    /// Create an empty open-boundary registry.
    pub fn new() -> Self {
        Self::default()
    }

    /// Register a new open-boundary zone and return its 1-based ID.
    /// Automatically normalizes `zone.normal`.
    pub fn add(&mut self, mut zone: OpenBoundaryZone) -> u32 {
        let id = (self.zones.len() + 1) as u32;
        zone.id = id;
        zone.normal = normalize3(zone.normal);
        self.zones.push(zone);
        id
    }

    /// Look up a zone by its 1-based ID.
    #[inline]
    pub fn get(&self, id: u32) -> Option<&OpenBoundaryZone> {
        if id == 0 {
            None
        } else {
            self.zones.get((id - 1) as usize)
        }
    }

    /// Look up a zone by name.
    pub fn get_by_name(&self, name: &str) -> Option<&OpenBoundaryZone> {
        self.zones.iter().find(|z| z.name == name)
    }
}

// ── Optional TOML configuration ──────────────────────────────────────────────

/// Optional TOML entry under `[[open_boundary.zones]]`.
#[derive(Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
pub struct OpenBoundaryZoneConfig {
    pub name: String,
    pub kind: OpenBoundaryKind,
    pub material: String,
    pub plane_origin: [f64; 3],
    pub normal: [f64; 3],
    pub thickness: f64,
    pub spacing: f64,
    #[serde(default = "default_neg_inf3")]
    pub aperture_min: [f64; 3],
    #[serde(default = "default_pos_inf3")]
    pub aperture_max: [f64; 3],
    /// `"uniform"`, `"parabolic"`, or `"extrapolated"`.
    pub velocity_mode: String,
    #[serde(default)]
    pub velocity: [f64; 3],
    #[serde(default)]
    pub v_max: f64,
    #[serde(default = "default_profile_axis")]
    pub profile_axis: usize,
    #[serde(default)]
    pub axis_min: f64,
    #[serde(default)]
    pub axis_max: f64,
    #[serde(default)]
    pub velocity_zero_gradient: bool,
    /// `"constant"` or `"extrapolated"`.
    pub pressure_mode: String,
    #[serde(default)]
    pub pressure: f64,
    #[serde(default)]
    pub pressure_zero_gradient: bool,
}

fn default_neg_inf3() -> [f64; 3] {
    [f64::NEG_INFINITY; 3]
}

fn default_pos_inf3() -> [f64; 3] {
    [f64::INFINITY; 3]
}

fn default_profile_axis() -> usize {
    2
}

#[derive(Deserialize, Clone, Default)]
#[serde(deny_unknown_fields)]
struct OpenBoundarySectionConfig {
    #[serde(default)]
    zones: Option<Vec<OpenBoundaryZoneConfig>>,
}

// ── 1st-order consistent MLS ghost-node solver (pure, allocation-free) ───────

/// Output of the 1st-order consistent MLS ghost-node interpolation at `x_b`.
#[derive(Clone, Copy, Debug)]
pub struct GhostNodeEstimate {
    /// Extrapolated pressure at the buffer particle `x_b` (Pa).
    pub pressure: f64,
    /// Extrapolated velocity at the buffer particle `x_b` (m/s).
    pub velocity: [f64; 3],
    /// Total kernel weight `Σ V_j W_jg` at the ghost node (diagnostic).
    pub weight_sum: f64,
    /// True if the 1st-order MLS linear system was well-conditioned; false if
    /// it fell back to 0th-order Shepard interpolation.
    pub first_order: bool,
}

/// Solve a 4×4 linear system `A x = b` in place via Gaussian elimination with
/// partial pivoting for 4 RHS columns simultaneously (`rhs[col][row]`).
/// Returns `true` if all pivots exceed `min_pivot`.
fn solve_4x4_multi(mut a: [[f64; 4]; 4], rhs: &mut [[f64; 4]; 4], min_pivot: f64) -> bool {
    for col in 0..4 {
        let mut pivot_row = col;
        let mut pivot_abs = a[col][col].abs();
        for r in (col + 1)..4 {
            let v = a[r][col].abs();
            if v > pivot_abs {
                pivot_abs = v;
                pivot_row = r;
            }
        }
        if pivot_abs <= min_pivot || !pivot_abs.is_finite() {
            return false;
        }
        if pivot_row != col {
            a.swap(col, pivot_row);
            for c in rhs.iter_mut() {
                c.swap(col, pivot_row);
            }
        }
        let inv_piv = 1.0 / a[col][col];
        for r in (col + 1)..4 {
            let factor = a[r][col] * inv_piv;
            a[r][col] = 0.0;
            for k in (col + 1)..4 {
                a[r][k] -= factor * a[col][k];
            }
            for c in rhs.iter_mut() {
                c[r] -= factor * c[col];
            }
        }
    }
    // Back-substitution.
    for col in (0..4).rev() {
        let inv_diag = 1.0 / a[col][col];
        for c in rhs.iter_mut() {
            let mut s = c[col];
            for k in (col + 1)..4 {
                s -= a[col][k] * c[k];
            }
            c[col] = s * inv_diag;
        }
    }
    true
}

/// Evaluate Tafuni et al. (2018) 1st-order consistent MLS ghost-node
/// interpolation for pressure and velocity at buffer position `x_b` from its
/// mirrored ghost node `x_g` over an iterator of fluid particle samples
/// `(pos, vel, pressure, vol)`.
///
/// Uses Neumaier compensated summation so the result is invariant to neighbor
/// traversal order across MPI rank decompositions. Automatically decouples
/// degenerate spatial axes (e.g. a single non-periodic 2-D layer) and falls
/// back to 0th-order Shepard interpolation when the ghost node has fewer than
/// enough non-coplanar neighbors. Returns `None` if `Σ V_j W_jg ≤ 1e-30`.
pub fn mls_ghost_node_interpolate<I>(
    x_b: [f64; 3],
    x_g: [f64; 3],
    h: f64,
    p_zero_grad: bool,
    v_zero_grad: bool,
    samples: I,
) -> Option<GhostNodeEstimate>
where
    I: IntoIterator<Item = ([f64; 3], [f64; 3], f64, f64)>,
{
    let inv_h = 1.0 / h;
    let r_cut2 = (2.0 * h) * (2.0 * h);

    // Symmetric 4×4 MLS moment matrix in dimensionless coordinates ξ = (x_j − x_g) / h.
    let mut m_sum = [[0.0f64; 4]; 4];
    let mut m_comp = [[0.0f64; 4]; 4];
    // 4 RHS vectors: [p, vx, vy, vz], each of length 4.
    let mut b_sum = [[0.0f64; 4]; 4];
    let mut b_comp = [[0.0f64; 4]; 4];

    for (pos_j, vel_j, p_j, vol_j) in samples {
        let dx = pos_j[0] - x_g[0];
        let dy = pos_j[1] - x_g[1];
        let dz = pos_j[2] - x_g[2];
        let r2 = dx * dx + dy * dy + dz * dz;
        if r2 >= r_cut2 {
            continue;
        }
        let w = KERNEL.w(r2.sqrt(), h);
        if w <= 0.0 {
            continue;
        }
        let wv = vol_j * w;
        let basis = [1.0, dx * inv_h, dy * inv_h, dz * inv_h];
        for r in 0..4 {
            let wb = wv * basis[r];
            for c in r..4 {
                neumaier_add(&mut m_sum[r][c], &mut m_comp[r][c], wb * basis[c]);
            }
            neumaier_add(&mut b_sum[0][r], &mut b_comp[0][r], wb * p_j);
            neumaier_add(&mut b_sum[1][r], &mut b_comp[1][r], wb * vel_j[0]);
            neumaier_add(&mut b_sum[2][r], &mut b_comp[2][r], wb * vel_j[1]);
            neumaier_add(&mut b_sum[3][r], &mut b_comp[3][r], wb * vel_j[2]);
        }
    }

    let mut m = [[0.0f64; 4]; 4];
    for r in 0..4 {
        for c in r..4 {
            let val = m_sum[r][c] + m_comp[r][c];
            m[r][c] = val;
            m[c][r] = val;
        }
    }
    let w_sum = m[0][0];
    if w_sum <= 1.0e-30 || !w_sum.is_finite() {
        return None;
    }

    let mut rhs = [[0.0f64; 4]; 4];
    for k in 0..4 {
        for r in 0..4 {
            rhs[k][r] = b_sum[k][r] + b_comp[k][r];
        }
    }

    // Shepard 0th-order fallback values.
    let inv_w = 1.0 / w_sum;
    let p_shepard = rhs[0][0] * inv_w;
    let v_shepard = [rhs[1][0] * inv_w, rhs[2][0] * inv_w, rhs[3][0] * inv_w];

    // Decouple degenerate spatial axes (e.g. a single non-periodic 2-D layer
    // where Δy == 0 for all neighbors) so the remaining axes remain 1st-order exact.
    for axis in 1..4 {
        if m[axis][axis] < 1.0e-10 * w_sum {
            for k in 0..4 {
                m[axis][k] = 0.0;
                m[k][axis] = 0.0;
                rhs[k][axis] = 0.0;
            }
            m[axis][axis] = 1.0;
        }
    }

    let min_pivot = 1.0e-6 * w_sum;
    if solve_4x4_multi(m, &mut rhs, min_pivot) {
        let dxi = [
            (x_b[0] - x_g[0]) * inv_h,
            (x_b[1] - x_g[1]) * inv_h,
            (x_b[2] - x_g[2]) * inv_h,
        ];
        let p_b = if p_zero_grad {
            rhs[0][0]
        } else {
            rhs[0][0] + rhs[0][1] * dxi[0] + rhs[0][2] * dxi[1] + rhs[0][3] * dxi[2]
        };
        let v_b = if v_zero_grad {
            [rhs[1][0], rhs[2][0], rhs[3][0]]
        } else {
            [
                rhs[1][0] + rhs[1][1] * dxi[0] + rhs[1][2] * dxi[1] + rhs[1][3] * dxi[2],
                rhs[2][0] + rhs[2][1] * dxi[0] + rhs[2][2] * dxi[1] + rhs[2][3] * dxi[2],
                rhs[3][0] + rhs[3][1] * dxi[0] + rhs[3][2] * dxi[1] + rhs[3][3] * dxi[2],
            ]
        };
        if p_b.is_finite() && v_b.iter().all(|x| x.is_finite()) {
            return Some(GhostNodeEstimate {
                pressure: p_b,
                velocity: v_b,
                weight_sum: w_sum,
                first_order: true,
            });
        }
    }

    Some(GhostNodeEstimate {
        pressure: p_shepard,
        velocity: v_shepard,
        weight_sum: w_sum,
        first_order: false,
    })
}

// ── Schedule systems ─────────────────────────────────────────────────────────

/// Setup system (`ScheduleSetupSet::PostSetup`): initializes the global tag
/// counter and tags any initially inserted fluid particles lying inside an
/// open-boundary buffer region (`s ∈ [−thickness, 0]` and inside aperture).
pub fn sph_open_boundary_setup(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    table: Res<SphMaterialTable>,
    mut ob: ResMut<SphOpenBoundaries>,
) {
    ob.next_tag_base = (atoms.natoms() as u32).saturating_add(1);
    if ob.zones.is_empty() {
        return;
    }

    let mut sph = registry.expect_mut::<SphAtom>("sph_open_boundary_setup");
    let nlocal = atoms.nlocal() as usize;
    for i in 0..nlocal {
        if is_rigid_boundary(sph.is_boundary[i]) {
            continue;
        }
        let pos = atoms.pos[i];
        for zone in &ob.zones {
            if !zone.in_aperture(pos) {
                continue;
            }
            let s = zone.signed_distance(pos);
            if s <= 0.0 && s >= -zone.thickness {
                sph.open_boundary_id[i] = zone.id as f64;
                atoms.vel[i] = zone.initial_velocity(pos);
                let p0 = zone.initial_pressure();
                let model = table.model(zone.material_idx);
                sph.pressure[i] = p0;
                sph.density[i] = model.density_from_pressure(p0);
                sph.dev_stress[i] = [0.0; 6];
                sph.dev_stress_elastic[i] = [0.0; 6];
                break;
            }
        }
    }
}

/// `PostInitialIntegration` system (runs before `DECIDE_REBUILD`): checks
/// whether any rank has an inlet buffer particle crossing `s > 0` (needs spawn)
/// or an outlet particle crossing `s < −thickness` (needs removal). If any rank
/// has a structural change, collectively sets `CommState::FullRebuild` so
/// `remove_ghost_atoms` discards ghosts before `sph_open_boundary_manage`.
pub fn sph_open_boundary_check_rebuild(
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    comm: Res<CommResource>,
    mut comm_state: ResMut<CurrentState<CommState>>,
    mut ob: ResMut<SphOpenBoundaries>,
) {
    ob.pending_structural = false;
    if ob.zones.is_empty() {
        return;
    }
    let sph = registry.expect::<SphAtom>("sph_open_boundary_check_rebuild");
    let nlocal = atoms.nlocal() as usize;
    let mut local_structural: usize = 0;

    for i in 0..nlocal {
        if is_rigid_boundary(sph.is_boundary[i]) {
            continue;
        }
        let pos = atoms.pos[i];
        let zid = sph.open_boundary_id[i].round() as u32;
        if zid > 0 {
            if let Some(zone) = ob.get(zid) {
                let s = zone.signed_distance(pos);
                match zone.kind {
                    OpenBoundaryKind::Inlet => {
                        if s > 0.0 {
                            local_structural += 1;
                        }
                    }
                    OpenBoundaryKind::Outlet => {
                        if s < -zone.thickness {
                            local_structural += 1;
                        }
                    }
                }
            }
        } else {
            // Guard: fluid particle that stepped completely past an outlet buffer.
            for zone in &ob.zones {
                if zone.kind == OpenBoundaryKind::Outlet
                    && zone.in_aperture(pos)
                    && zone.signed_distance(pos) < -zone.thickness
                {
                    local_structural += 1;
                    break;
                }
            }
        }
    }

    let global_structural = comm.all_reduce_sum_f64(local_structural as f64);
    if global_structural > 0.0 {
        ob.pending_structural = true;
        comm_state.0 = CommState::FullRebuild;
    }
}

/// Descriptor for a replacement inlet buffer particle to spawn.
struct SpawnRecord {
    zone_id: u32,
    pos: [f64; 3],
    vel: [f64; 3],
    mass: f64,
    density: f64,
    pressure: f64,
    h: f64,
    mat_idx: u32,
}

/// `PreExchange` system (runs before `SHRINK_WRAP` / `PBC` / `EXCHANGE`):
/// - Demotes free fluid particles entering an outlet buffer (`s ≤ 0`) to outlet
///   buffer particles (non-structural, runs every step).
/// - When `pending_structural` is set (`atoms.nghost() == 0` guaranteed),
///   promotes crossed inlet buffer particles (`s > 0`) to free fluid and spawns
///   replacement buffer particles at `x − thickness · normal`, removes exited
///   outlet buffer particles (`s < −thickness`), and updates `global_natoms`
///   and deterministic unique tags identically across all MPI ranks.
pub fn sph_open_boundary_manage(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    table: Res<SphMaterialTable>,
    comm: Res<CommResource>,
    mut ob: ResMut<SphOpenBoundaries>,
) {
    if ob.zones.is_empty() {
        return;
    }

    // 1. Non-structural fluid -> outlet buffer transition (runs every step).
    {
        let mut sph = registry.expect_mut::<SphAtom>("sph_open_boundary_manage_demote");
        let nlocal = atoms.nlocal() as usize;
        for i in 0..nlocal {
            if is_rigid_boundary(sph.is_boundary[i]) || is_open_boundary(sph.open_boundary_id[i]) {
                continue;
            }
            let pos = atoms.pos[i];
            for zone in &ob.zones {
                if zone.kind == OpenBoundaryKind::Outlet && zone.in_aperture(pos) {
                    let s = zone.signed_distance(pos);
                    if s <= 0.0 && s >= -zone.thickness {
                        sph.open_boundary_id[i] = zone.id as f64;
                        break;
                    }
                }
            }
        }
    }

    if !ob.pending_structural {
        return;
    }
    ob.pending_structural = false;
    assert_eq!(
        atoms.nghost(),
        0,
        "sph_open_boundary_manage requires nghost == 0 (FullRebuild must have cleared ghosts)"
    );

    // 2. Collect local spawns (inlet promotion + replacement) and removals (outlet exit).
    let nzones = ob.zones.len();
    let mut local_spawn_per_zone = vec![0usize; nzones];
    let mut local_remove_per_zone = vec![0usize; nzones];
    let mut spawns: Vec<SpawnRecord> = Vec::new();
    let mut remove_indices: Vec<usize> = Vec::new();

    {
        let mut sph = registry.expect_mut::<SphAtom>("sph_open_boundary_manage_scan");
        let nlocal = atoms.nlocal() as usize;
        for i in 0..nlocal {
            if is_rigid_boundary(sph.is_boundary[i]) {
                continue;
            }
            let pos = atoms.pos[i];
            let zid = sph.open_boundary_id[i].round() as u32;
            if zid > 0 {
                let zidx = (zid - 1) as usize;
                let zone = &ob.zones[zidx];
                let s = zone.signed_distance(pos);
                match zone.kind {
                    OpenBoundaryKind::Inlet => {
                        if s > 0.0 {
                            // Promote crossed buffer particle to free fluid.
                            sph.open_boundary_id[i] = 0.0;
                            // Spawn replacement at back of inlet buffer.
                            let pos_new = [
                                pos[0] - zone.thickness * zone.normal[0],
                                pos[1] - zone.thickness * zone.normal[1],
                                pos[2] - zone.thickness * zone.normal[2],
                            ];
                            let vel_new = match zone.prescribed_velocity(pos_new) {
                                Some(v) => v,
                                None => atoms.vel[i],
                            };
                            let (p_new, rho_new) = match zone.pressure_bc {
                                PressureBc::Constant(p0) => {
                                    (p0, table.model(zone.material_idx).density_from_pressure(p0))
                                }
                                PressureBc::Extrapolated { .. } => {
                                    (sph.pressure[i], sph.density[i])
                                }
                            };
                            spawns.push(SpawnRecord {
                                zone_id: zone.id,
                                pos: pos_new,
                                vel: vel_new,
                                mass: sph.particle_mass[i],
                                density: rho_new,
                                pressure: p_new,
                                h: sph.h[i],
                                mat_idx: atoms.atom_type[i],
                            });
                            local_spawn_per_zone[zidx] += 1;
                        }
                    }
                    OpenBoundaryKind::Outlet => {
                        if s < -zone.thickness {
                            remove_indices.push(i);
                            local_remove_per_zone[zidx] += 1;
                        }
                    }
                }
            } else {
                for (zidx, zone) in ob.zones.iter().enumerate() {
                    if zone.kind == OpenBoundaryKind::Outlet
                        && zone.in_aperture(pos)
                        && zone.signed_distance(pos) < -zone.thickness
                    {
                        remove_indices.push(i);
                        local_remove_per_zone[zidx] += 1;
                        break;
                    }
                }
            }
        }
    }

    // 3. Collective accounting for global_natoms, zone counters, and unique tags.
    let local_spawns = spawns.len() as u64;
    let local_removes = remove_indices.len() as u64;
    let global_spawns = comm.all_reduce_sum_f64(local_spawns as f64).round() as u64;
    let global_removes = comm.all_reduce_sum_f64(local_removes as f64).round() as u64;
    let max_local_spawns = (-comm.all_reduce_min_f64(-(local_spawns as f64))).round() as u32;

    for zidx in 0..nzones {
        let gs = comm
            .all_reduce_sum_f64(local_spawn_per_zone[zidx] as f64)
            .round() as u64;
        let gr = comm
            .all_reduce_sum_f64(local_remove_per_zone[zidx] as f64)
            .round() as u64;
        ob.zones[zidx].total_spawned += gs;
        ob.zones[zidx].total_removed += gr;
    }

    let new_global_natoms = atoms
        .natoms()
        .checked_add(global_spawns)
        .expect("global particle count overflow during open-boundary spawn")
        .checked_sub(global_removes)
        .expect("global particle count underflow during open-boundary removal");

    // 4. Execute removals in descending index order so swap_remove indices stay valid.
    remove_indices.sort_unstable();
    for &idx in remove_indices.iter().rev() {
        ParticleStore::new(&mut atoms, &registry)
            .swap_remove(idx)
            .expect("open-boundary outlet swap_remove must succeed when nghost == 0");
    }

    // 5. Execute spawns with globally unique deterministic tags.
    let rank = comm.rank() as u32;
    let size = comm.size().max(1) as u32;
    let tag_base = ob.next_tag_base;
    for (k, rec) in spawns.iter().enumerate() {
        ParticleStore::new(&mut atoms, &registry)
            .push_default_local(new_global_natoms)
            .expect("open-boundary inlet push_default_local must succeed when nghost == 0");
        let idx = atoms.len() - 1;
        let tag = tag_base
            .wrapping_add((k as u32).wrapping_mul(size))
            .wrapping_add(rank);
        atoms.tag[idx] = tag;
        atoms.origin_index[idx] = 0;
        atoms.cutoff_radius[idx] = rec.h;
        atoms.image[idx] = [0, 0, 0];
        atoms.is_ghost[idx] = false;
        atoms.pos[idx] = rec.pos;
        atoms.vel[idx] = rec.vel;
        atoms.force[idx] = [0.0; 3];
        atoms.mass[idx] = rec.mass;
        atoms.inv_mass[idx] = 1.0 / rec.mass;
        atoms.atom_type[idx] = rec.mat_idx;

        let mut sph = registry.expect_mut::<SphAtom>("sph_open_boundary_manage_spawn");
        sph.h[idx] = rec.h;
        sph.density[idx] = rec.density;
        sph.pressure[idx] = rec.pressure;
        sph.dev_stress[idx] = [0.0; 6];
        sph.dev_stress_elastic[idx] = [0.0; 6];
        sph.temperature[idx] = 0.0;
        sph.velgrad[idx] = [0.0; 9];
        sph.drho_dt[idx] = 0.0;
        sph.lap_t[idx] = 0.0;
        sph.particle_mass[idx] = rec.mass;
        sph.is_boundary[idx] = 0.0;
        sph.boundary_vel[idx] = [0.0; 3];
        sph.boundary_acc[idx] = [0.0; 3];
        sph.rigid_body_id[idx] = 0.0;
        sph.rigid_body_offset[idx] = [0.0; 3];
        sph.bnd_w_sum[idx] = 0.0;
        sph.bnd_p_num[idx] = 0.0;
        sph.bnd_s_num[idx] = [0.0; 6];
        sph.bnd_v_num[idx] = [0.0; 3];
        sph.bnd_visc_vel[idx] = [0.0; 3];
        sph.grad_rho[idx] = [0.0; 3];
        sph.grad_rho_next[idx] = [0.0; 3];
        sph.grad_rho_valid[idx] = 0.0;
        sph.grad_rho_valid_next[idx] = 0.0;
        sph.open_boundary_id[idx] = rec.zone_id as f64;
    }

    ob.next_tag_base = tag_base.wrapping_add(max_local_spawns.wrapping_mul(size));
    atoms.set_global_natoms(new_global_natoms);
}

/// Choose the dominant transverse axis (most orthogonal to `normal`) for fast
/// 1-D spatial binning of fluid particles in the ghost-node support strip.
#[inline]
fn dominant_transverse_axis(normal: [f64; 3], ap_min: [f64; 3], ap_max: [f64; 3]) -> usize {
    // Prefer an axis nearly orthogonal to `normal` with the largest finite span;
    // fall back to the axis with smallest |normal[d]|.
    let mut best_axis = 0usize;
    let mut best_score = -1.0f64;
    for d in 0..3 {
        if normal[d].abs() > 0.9 {
            continue;
        }
        let span = ap_max[d] - ap_min[d];
        let score = if span.is_finite() && span > 0.0 {
            span
        } else {
            1.0 - normal[d].abs()
        };
        if score > best_score {
            best_score = score;
            best_axis = d;
        }
    }
    best_axis
}

/// `PreForce` system (runs after `sph_halo`, before `sph_bnd_extrap` and
/// `sph_halo_bnd`): updates every local open-boundary buffer particle's
/// velocity, pressure, and inverse-EOS density using either its prescribed BC
/// or Tafuni et al. (2018) 1st-order MLS ghost-node interpolation from interior
/// fluid particles (local + MPI/periodic ghosts).
pub fn sph_open_boundary_interpolate(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    table: Res<SphMaterialTable>,
    mut ob: ResMut<SphOpenBoundaries>,
) {
    let ob = &mut *ob;
    if ob.zones.is_empty() {
        return;
    }

    let nlocal = atoms.nlocal() as usize;
    let ntotal = atoms.len();
    let nzones = ob.zones.len();
    let mut sph = registry.expect_mut::<SphAtom>("sph_open_boundary_interpolate");

    for zidx in 0..nzones {
        let zone = ob.zones[zidx].clone();
        let model = *table.model(zone.material_idx);

        if !zone.needs_interpolation() {
            // Purely prescribed zone: O(N_local) pass with no neighbor lookup.
            for i in 0..nlocal {
                if sph.open_boundary_id[i].round() as u32 != zone.id {
                    continue;
                }
                let pos = atoms.pos[i];
                atoms.vel[i] = zone.initial_velocity(pos);
                let p_raw = zone.initial_pressure();
                let p_b = clamp_model_pressure(p_raw, &model);
                sph.pressure[i] = p_b;
                sph.density[i] = model.density_from_pressure(p_b);
                sph.dev_stress[i] = [0.0; 6];
                sph.dev_stress_elastic[i] = [0.0; 6];
            }
            continue;
        }

        // Determine max smoothing length among local buffer particles in this zone.
        let mut h_max = 0.0f64;
        let mut has_local = false;
        for i in 0..nlocal {
            if sph.open_boundary_id[i].round() as u32 == zone.id {
                h_max = h_max.max(sph.h[i]);
                has_local = true;
            }
        }
        if !has_local || h_max <= 0.0 {
            continue;
        }

        // Collect all interior fluid particles (local + MPI/periodic ghosts) in
        // the ghost-node support strip: s ∈ [−2h, thickness + 2h].
        let support = 2.0 * h_max;
        let s_min = -support;
        let s_max = zone.thickness + support;
        let mut axis_min = [f64::INFINITY; 3];
        let mut axis_max = [f64::NEG_INFINITY; 3];

        ob.strip_indices.clear();
        for j in 0..ntotal {
            if is_rigid_boundary(sph.is_boundary[j]) || is_open_boundary(sph.open_boundary_id[j]) {
                continue;
            }
            let pj = atoms.pos[j];
            let sj = zone.signed_distance(pj);
            if sj < s_min || sj > s_max {
                continue;
            }
            if pj[0] < zone.aperture_min[0] - support
                || pj[0] > zone.aperture_max[0] + support
                || pj[1] < zone.aperture_min[1] - support
                || pj[1] > zone.aperture_max[1] + support
                || pj[2] < zone.aperture_min[2] - support
                || pj[2] > zone.aperture_max[2] + support
            {
                continue;
            }
            for d in 0..3 {
                axis_min[d] = axis_min[d].min(pj[d]);
                axis_max[d] = axis_max[d].max(pj[d]);
            }
            ob.strip_indices.push(j);
        }

        // Pick the transverse axis with the largest actual fluid span for 1-D binning.
        let t_axis = dominant_transverse_axis(zone.normal, axis_min, axis_max);
        let t_min = axis_min[t_axis];
        let t_max = axis_max[t_axis];

        // Build 1-D transverse linked-list bins (cell width = 2h) for O(1) lookup.
        let inv_cell = 1.0 / support;
        let nbins = if ob.strip_indices.is_empty() || !t_min.is_finite() {
            1usize
        } else {
            (((t_max - t_min) * inv_cell).floor() as usize + 1).clamp(1, 2048)
        };
        ob.bin_head.clear();
        ob.bin_head.resize(nbins, -1);
        ob.bin_next.clear();
        ob.bin_next.resize(ob.strip_indices.len(), -1);
        for (k, &j) in ob.strip_indices.iter().enumerate() {
            let b = (((atoms.pos[j][t_axis] - t_min) * inv_cell).floor() as isize)
                .clamp(0, (nbins - 1) as isize) as usize;
            ob.bin_next[k] = ob.bin_head[b];
            ob.bin_head[b] = k as i32;
        }

        let p_zero_grad = matches!(
            zone.pressure_bc,
            PressureBc::Extrapolated {
                zero_gradient: true,
                ..
            }
        );
        let v_zero_grad = matches!(
            zone.velocity_bc,
            VelocityBc::Extrapolated {
                zero_gradient: true,
                ..
            }
        );

        for i in 0..nlocal {
            if sph.open_boundary_id[i].round() as u32 != zone.id {
                continue;
            }
            let x_b = atoms.pos[i];
            let x_g = zone.ghost_node(x_b);
            let h_i = sph.h[i];

            let est = if ob.strip_indices.is_empty() {
                None
            } else {
                let center_bin = (((x_g[t_axis] - t_min) * inv_cell).floor() as isize)
                    .clamp(0, (nbins - 1) as isize);
                let b_lo = (center_bin - 1).max(0) as usize;
                let b_hi = (center_bin + 1).min((nbins - 1) as isize) as usize;
                let samples = (b_lo..=b_hi).flat_map(|b| {
                    let mut cur = ob.bin_head[b];
                    let strip = &ob.strip_indices;
                    let next = &ob.bin_next;
                    let pos_arr = &atoms.pos;
                    let vel_arr = &atoms.vel;
                    let p_arr = &sph.pressure;
                    let m_arr = &sph.particle_mass;
                    let rho_arr = &sph.density;
                    std::iter::from_fn(move || {
                        if cur < 0 {
                            return None;
                        }
                        let k = cur as usize;
                        cur = next[k];
                        let j = strip[k];
                        let vol_j = m_arr[j] / rho_arr[j].max(1.0e-12);
                        Some((pos_arr[j], vel_arr[j], p_arr[j], vol_j))
                    })
                });
                mls_ghost_node_interpolate(x_b, x_g, h_i, p_zero_grad, v_zero_grad, samples)
            };

            // Apply velocity BC.
            atoms.vel[i] = match &zone.velocity_bc {
                VelocityBc::Uniform(_) | VelocityBc::Parabolic { .. } => {
                    zone.prescribed_velocity(x_b).unwrap()
                }
                VelocityBc::Extrapolated { fallback, .. } => match est {
                    Some(e) => e.velocity,
                    None => *fallback,
                },
            };

            // Apply pressure + inverse-EOS density BC.
            let p_raw = match zone.pressure_bc {
                PressureBc::Constant(p0) => p0,
                PressureBc::Extrapolated { fallback, .. } => match est {
                    Some(e) => e.pressure,
                    None => fallback,
                },
            };
            let p_b = clamp_model_pressure(p_raw, &model);
            sph.pressure[i] = p_b;
            sph.density[i] = model.density_from_pressure(p_b);
            sph.dev_stress[i] = [0.0; 6];
            sph.dev_stress_elastic[i] = [0.0; 6];
        }
    }
}

#[inline]
fn clamp_model_pressure(p: f64, model: &ConstitutiveModel) -> f64 {
    match model {
        ConstitutiveModel::Granular(_) => p.max(0.0),
        ConstitutiveModel::Newtonian(fl) => {
            if fl.clamp_negative_pressure {
                p.max(0.0)
            } else {
                p
            }
        }
    }
}

/// `PostForce` system: zeroes forces on open-boundary buffer particles so
/// Velocity Verlet advects them cleanly at their assigned velocities without
/// spurious acceleration from the truncated outer edge of the buffer.
pub fn sph_open_boundary_kinematics(mut atoms: ResMut<Atom>, registry: Res<AtomDataRegistry>) {
    let sph = registry.expect::<SphAtom>("sph_open_boundary_kinematics");
    for i in 0..atoms.nlocal() as usize {
        if is_open_boundary(sph.open_boundary_id[i]) {
            atoms.force[i] = [0.0; 3];
        }
    }
}

// ── Plugin ───────────────────────────────────────────────────────────────────

/// Registers the Tafuni et al. (2018) open Inlet/Outlet buffer systems and the
/// [`SphOpenBoundaries`] resource.
///
/// Zones can be added either via `[[open_boundary.zones]]` in TOML or
/// programmatically in a `ScheduleSetupSet::Setup` system (or before
/// `app.start()`).
pub struct SphOpenBoundaryPlugin;

impl Plugin for SphOpenBoundaryPlugin {
    fn build(&self, app: &mut App) {
        if app.get_resource_ref::<SphOpenBoundaries>().is_none() {
            let mut ob = SphOpenBoundaries::new();
            let cfg = Config::load::<OpenBoundarySectionConfig>(app, "open_boundary");
            if let Some(zones) = cfg.zones {
                let table = app
                    .get_resource_ref::<SphMaterialTable>()
                    .expect("SphOpenBoundaryPlugin requires SphAtomPlugin / SphMaterialTable");
                for z in zones {
                    let mat_idx = table.index_of(&z.material).unwrap_or_else(|| {
                        panic!(
                            "unknown material '{}' in [[open_boundary.zones]]; available: {:?}",
                            z.material, table.names
                        )
                    });
                    let velocity_bc = match z.velocity_mode.as_str() {
                        "uniform" => VelocityBc::Uniform(z.velocity),
                        "parabolic" => VelocityBc::Parabolic {
                            v_max: z.v_max,
                            flow_dir: normalize3(z.normal),
                            profile_axis: z.profile_axis,
                            axis_min: z.axis_min,
                            axis_max: z.axis_max,
                        },
                        "extrapolated" => VelocityBc::Extrapolated {
                            fallback: z.velocity,
                            zero_gradient: z.velocity_zero_gradient,
                        },
                        other => panic!("unknown open_boundary velocity_mode '{other}'"),
                    };
                    let pressure_bc = match z.pressure_mode.as_str() {
                        "constant" => PressureBc::Constant(z.pressure),
                        "extrapolated" => PressureBc::Extrapolated {
                            fallback: z.pressure,
                            zero_gradient: z.pressure_zero_gradient,
                        },
                        other => panic!("unknown open_boundary pressure_mode '{other}'"),
                    };
                    ob.add(OpenBoundaryZone {
                        id: 0,
                        name: z.name,
                        kind: z.kind,
                        plane_origin: z.plane_origin,
                        normal: z.normal,
                        thickness: z.thickness,
                        spacing: z.spacing,
                        aperture_min: z.aperture_min,
                        aperture_max: z.aperture_max,
                        velocity_bc,
                        pressure_bc,
                        material_idx: mat_idx,
                        total_spawned: 0,
                        total_removed: 0,
                    });
                }
            }
            app.add_resource(ob);
        }

        app.add_setup_system(sph_open_boundary_setup, ScheduleSetupSet::PostSetup)
            .add_update_system(
                sph_open_boundary_check_rebuild
                    .label("sph_ob_check")
                    .before(DECIDE_REBUILD),
                ParticleSimScheduleSet::PostInitialIntegration,
            )
            .add_update_system(
                sph_open_boundary_manage
                    .label("sph_ob_manage")
                    .before(SHRINK_WRAP),
                ParticleSimScheduleSet::PreExchange,
            )
            .add_update_system(
                sph_open_boundary_interpolate
                    .label("sph_ob_interp")
                    .after("sph_halo")
                    .before("sph_bnd_extrap"),
                ParticleSimScheduleSet::PreForce,
            )
            .add_update_system(
                sph_open_boundary_kinematics.label("sph_ob_kinematics"),
                ParticleSimScheduleSet::PostForce,
            );
    }
}

// ── Unit tests ───────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ghost_node_reflects_across_interface_plane() {
        let zone = OpenBoundaryZone {
            id: 1,
            name: "inlet".into(),
            kind: OpenBoundaryKind::Inlet,
            plane_origin: [0.0, 0.0, 0.0],
            normal: [1.0, 0.0, 0.0],
            thickness: 0.004,
            spacing: 0.001,
            aperture_min: [f64::NEG_INFINITY; 3],
            aperture_max: [f64::INFINITY; 3],
            velocity_bc: VelocityBc::Uniform([1.0, 0.0, 0.0]),
            pressure_bc: PressureBc::Constant(0.0),
            material_idx: 0,
            total_spawned: 0,
            total_removed: 0,
        };
        let xb = [-0.0025, 0.003, 0.007];
        assert!((zone.signed_distance(xb) - (-0.0025)).abs() < 1e-15);
        let xg = zone.ghost_node(xb);
        assert!((xg[0] - 0.0025).abs() < 1e-15);
        assert!((xg[1] - 0.003).abs() < 1e-15);
        assert!((xg[2] - 0.007).abs() < 1e-15);
    }

    #[test]
    fn mls_ghost_node_reproduces_linear_pressure_and_velocity_exactly_in_3d() {
        // Linear pressure p(x) = 100 - 120*x + 15*y - 40*z
        // Linear velocity v(x) = [2 + 10*x - 5*z, -1 + 3*y, 0.5 - 2*x + 4*z]
        let p_fn = |x: [f64; 3]| 100.0 - 120.0 * x[0] + 15.0 * x[1] - 40.0 * x[2];
        let v_fn = |x: [f64; 3]| {
            [
                2.0 + 10.0 * x[0] - 5.0 * x[2],
                -1.0 + 3.0 * x[1],
                0.5 - 2.0 * x[0] + 4.0 * x[2],
            ]
        };

        let dx = 0.001;
        let h = 1.3 * dx;
        let vol = dx * dx * dx;
        let x_b = [-0.0015, 0.0, 0.0];
        let x_g = [0.0015, 0.0, 0.0];

        // Irregular 3D fluid cloud around x_g (x > 0).
        let mut samples = Vec::new();
        for ix in 0..6 {
            for iy in -3..=3 {
                for iz in -3..=3 {
                    let pos = [
                        (ix as f64 + 0.5) * dx + 0.07 * dx * ((iy + iz) as f64).sin(),
                        iy as f64 * dx + 0.05 * dx * (ix as f64).cos(),
                        iz as f64 * dx,
                    ];
                    samples.push((pos, v_fn(pos), p_fn(pos), vol));
                }
            }
        }

        let est = mls_ghost_node_interpolate(x_b, x_g, h, false, false, samples.iter().copied())
            .expect("MLS estimate must succeed");
        assert!(est.first_order, "3D cloud must solve full 1st-order MLS");
        assert!(
            (est.pressure - p_fn(x_b)).abs() < 1e-10,
            "pressure mismatch: got {}, expected {}",
            est.pressure,
            p_fn(x_b)
        );
        let v_exp = v_fn(x_b);
        for d in 0..3 {
            assert!(
                (est.velocity[d] - v_exp[d]).abs() < 1e-10,
                "vel[{d}] mismatch: got {}, expected {}",
                est.velocity[d],
                v_exp[d]
            );
        }

        // Order-independence check (reversed sample order must match to ~1e-13).
        let est_rev =
            mls_ghost_node_interpolate(x_b, x_g, h, false, false, samples.iter().rev().copied())
                .unwrap();
        assert!((est.pressure - est_rev.pressure).abs() < 1e-12);
        for d in 0..3 {
            assert!((est.velocity[d] - est_rev.velocity[d]).abs() < 1e-12);
        }
    }

    #[test]
    fn mls_ghost_node_handles_degenerate_2d_slab_exact_in_xz() {
        // Single non-periodic y-layer (y == 0 for all particles):
        // linear in (x, z) must still be reproduced to machine precision.
        let p_fn = |x: [f64; 3]| 50.0 - 80.0 * x[0] + 25.0 * x[2];
        let v_fn = |x: [f64; 3]| [1.5 - 4.0 * x[0] + 6.0 * x[2], 0.0, -0.3 + 2.0 * x[0]];

        let dx = 0.001;
        let h = 1.3 * dx;
        let vol = dx * dx * dx;
        let x_b = [-0.0015, 0.0, 0.005];
        let x_g = [0.0015, 0.0, 0.005];

        let mut samples = Vec::new();
        for ix in 0..6 {
            for iz in 2..=8 {
                let pos = [(ix as f64 + 0.5) * dx, 0.0, iz as f64 * dx];
                samples.push((pos, v_fn(pos), p_fn(pos), vol));
            }
        }

        let est = mls_ghost_node_interpolate(x_b, x_g, h, false, false, samples)
            .expect("2D slab MLS must succeed");
        assert!(est.first_order);
        assert!((est.pressure - p_fn(x_b)).abs() < 1e-10);
        let v_exp = v_fn(x_b);
        for d in 0..3 {
            assert!((est.velocity[d] - v_exp[d]).abs() < 1e-10);
        }
    }
}
