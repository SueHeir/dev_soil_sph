//! # soil_sph_sdf_wall — arbitrary STL / SDF solid walls for SPH particle-wall contact
//!
//! The existing `dev_soil_sph` boundary treatment represents every solid with
//! layers of frozen boundary particles (Adami et al. 2012). That works for
//! boxes, but an arbitrary CAD surface (a footpad, a nozzle bell, a scanned
//! terrain patch) would have to be voxelised into particles first. This crate
//! instead represents a solid by its **signed distance field** and lets every
//! free SPH particle feel it directly:
//!
//! - **STL** surfaces are loaded with `field_geom::read_stl_file` and wrapped in
//!   a BVH-accelerated `field_geom::MeshSdf` (exact closest point, angle-weighted
//!   pseudonormal or generalised-winding-number sign).
//! - **Analytic** spheres and boxes (`field_geom::Sphere`, `field_geom::Box3`)
//!   go through the same `SignedDistanceField` trait, which is what the parity
//!   gates compare the mesh against.
//!
//! ## Contact law
//!
//! For a particle at `x` with velocity `v`, and a body translating rigidly with
//! constant velocity `u_w` (offset `u_w t` from its input pose), let
//! `φ = sdf(x − u_w t)` (positive in the fluid) and `n = ∇φ` (outward unit
//! normal). Within the contact range `φ < r₀` the particle receives the
//! acceleration
//!
//! ```text
//! a = max(0, k (r₀ − φ) − γ (v − u_w)·n) · n
//! ```
//!
//! a linear spring–dashpot in the normal direction that never pulls (no
//! adhesion). `k` (1/s²), `γ` (1/s) and `r₀` (m) are per-body inputs. With
//! `γ = 0` the particle-wall collision is elastic, with analytic maximum
//! penetration `v₀/√k` below `r₀` and contact time `π/√k`; under gravity a
//! damped particle comes to rest at `φ = r₀ − g/k`. Those closed forms are the
//! analytical gates in this crate's tests and in `examples/sdf_wall_verify`.
//! The force on the particle is `m a` and the equal and opposite reaction is
//! accumulated on the body (rank-local; the caller all-reduces it).
//!
//! The law is a per-particle, owner-only gather: each rank evaluates its own
//! particles against a replicated, read-only geometry, so the result is
//! independent of the MPI decomposition by construction (no halo traffic, no
//! atomics — a future device port can run one thread per particle).
//!
//! Tangential friction and rotating/6-DOF bodies are not modelled here.

#![allow(clippy::needless_range_loop)]

use std::path::Path;

use field_geom::{
    read_stl_file, Aabb, Box3, MeshSdf, SdfQuery, SignMethod, SignedDistanceField, Sphere,
    TriangleMesh,
};
use grass_app::prelude::*;
use grass_scheduler::prelude::*;
use serde::Deserialize;
use soil_core::{Atom, AtomDataRegistry, Config, ParticleSimScheduleSet};
use soil_sph_atom::SphAtom;

// ── Contact law ──────────────────────────────────────────────────────────────

/// Normal spring–dashpot wall contact law (per unit particle mass).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WallContactLaw {
    /// Spring stiffness per unit mass `k` (1/s²).
    pub stiffness: f64,
    /// Normal dashpot rate `γ` (1/s); `0` = elastic.
    pub damping: f64,
    /// Contact range `r₀` (m): the force acts while `φ < r₀`.
    pub cutoff: f64,
}

impl WallContactLaw {
    /// Acceleration on a particle at signed distance `phi` with outward wall
    /// normal `n` and wall-relative velocity `v_rel`, or `None` outside the
    /// contact range. Never attractive.
    #[inline]
    pub fn accel(&self, phi: f64, n: [f64; 3], v_rel: [f64; 3]) -> Option<[f64; 3]> {
        if phi >= self.cutoff {
            return None;
        }
        let vn = v_rel[0] * n[0] + v_rel[1] * n[1] + v_rel[2] * n[2];
        let a = (self.stiffness * (self.cutoff - phi) - self.damping * vn).max(0.0);
        Some([a * n[0], a * n[1], a * n[2]])
    }

    /// Analytic elastic (`γ = 0`) maximum penetration below `r₀` for a normal
    /// approach speed `v0`: `v0 / √k`.
    pub fn elastic_max_penetration(&self, v0: f64) -> f64 {
        v0 / self.stiffness.sqrt()
    }

    /// Analytic elastic (`γ = 0`) contact duration `π / √k`.
    pub fn elastic_contact_time(&self) -> f64 {
        std::f64::consts::PI / self.stiffness.sqrt()
    }

    /// Analytic static rest distance under a body acceleration of magnitude `g`
    /// pressing the particle onto a flat wall: `r₀ − g/k`.
    pub fn rest_distance(&self, g: f64) -> f64 {
        self.cutoff - g / self.stiffness
    }
}

// ── Geometry ─────────────────────────────────────────────────────────────────

/// A solid wall body: an SDF, its contact law, and a constant translation.
pub struct SdfWallBody {
    /// Body name (diagnostics).
    pub name: String,
    /// The solid's signed distance field (negative inside the solid).
    pub sdf: Box<dyn SignedDistanceField + Send + Sync>,
    /// Contact law.
    pub law: WallContactLaw,
    /// Rigid translation velocity `u_w` (m/s) of the body.
    pub velocity: [f64; 3],
    /// Body bounds (input pose) — broad-phase rejection.
    bounds: Aabb,
}

impl SdfWallBody {
    /// Wrap an SDF as a wall body.
    pub fn new(
        name: impl Into<String>,
        sdf: Box<dyn SignedDistanceField + Send + Sync>,
        law: WallContactLaw,
        velocity: [f64; 3],
    ) -> Self {
        assert!(
            law.stiffness > 0.0 && law.cutoff > 0.0 && law.damping >= 0.0,
            "sdf_wall: stiffness and cutoff must be > 0 and damping >= 0"
        );
        let bounds = sdf.bounds();
        Self { name: name.into(), sdf, law, velocity, bounds }
    }

    /// SDF query at world point `x` and time `t`, or `None` if `x` is provably
    /// farther than the contact range from the body's bounding box.
    /// `closest_point` lies on the translated surface in the same world frame as `x`.
    #[inline]
    pub fn query(&self, x: [f64; 3], t: f64) -> Option<SdfQuery> {
        let p = [
            x[0] - self.velocity[0] * t,
            x[1] - self.velocity[1] * t,
            x[2] - self.velocity[2] * t,
        ];
        let r0 = self.law.cutoff;
        if self.bounds.distance_sq_to_point(p) >= r0 * r0 {
            return None;
        }
        let mut q = self.sdf.query(p);
        // Only the point needs the inverse translation; distance and normal are unchanged.
        for d in 0..3 {
            q.closest_point[d] += self.velocity[d] * t;
        }
        Some(q)
    }

    /// Contact acceleration on a particle at `x` with velocity `v` at time `t`,
    /// with the signed distance it was evaluated at.
    #[inline]
    pub fn contact(&self, x: [f64; 3], v: [f64; 3], t: f64) -> Option<([f64; 3], f64)> {
        let q = self.query(x, t)?;
        let v_rel = [
            v[0] - self.velocity[0],
            v[1] - self.velocity[1],
            v[2] - self.velocity[2],
        ];
        self.law
            .accel(q.signed_distance, q.normal, v_rel)
            .map(|a| (a, q.signed_distance))
    }
}

/// Load an STL surface as a [`MeshSdf`], applying `scale` then `translate`, and
/// rejecting a non-watertight surface unless the winding-number sign is used.
pub fn load_stl_sdf(
    path: impl AsRef<Path>,
    scale: f64,
    translate: [f64; 3],
    sign_method: SignMethod,
) -> Result<MeshSdf, String> {
    let path = path.as_ref();
    let mut mesh: TriangleMesh =
        read_stl_file(path).map_err(|e| format!("sdf_wall: reading {}: {e}", path.display()))?;
    if scale != 1.0 {
        mesh.scale(scale);
    }
    if translate != [0.0; 3] {
        mesh.translate(translate);
    }
    let sdf = MeshSdf::from_mesh_with_sign_method(&mesh, sign_method)
        .map_err(|e| format!("sdf_wall: {}: {e}", path.display()))?;
    if sign_method == SignMethod::Pseudonormal && !sdf.topology().is_watertight() {
        return Err(format!(
            "sdf_wall: {} is not watertight ({:?}); pseudonormal sign classification needs a \
             closed, consistently oriented surface — repair it or set sign_method = \"winding_number\"",
            path.display(),
            sdf.topology()
        ));
    }
    Ok(sdf)
}

// ── Config ───────────────────────────────────────────────────────────────────

/// One `[[sdf_wall.bodies]]` entry.
#[derive(Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
pub struct SdfWallBodyConfig {
    /// Body name.
    pub name: String,
    /// `"stl"` (needs `stl`), `"sphere"` (needs `center`, `radius`) or `"box"`
    /// (needs `min`, `max`).
    pub shape: String,
    /// STL path (binary or ASCII), relative to the working directory.
    #[serde(default)]
    pub stl: Option<String>,
    /// STL uniform scale factor applied before `translate`; default 1.
    #[serde(default)]
    pub scale: Option<f64>,
    /// STL translation (m); default zero.
    #[serde(default)]
    pub translate: Option<[f64; 3]>,
    /// `"pseudonormal"` (default; requires a watertight STL) or `"winding_number"`.
    #[serde(default)]
    pub sign_method: Option<String>,
    /// Sphere centre (m).
    #[serde(default)]
    pub center: Option<[f64; 3]>,
    /// Sphere radius (m).
    #[serde(default)]
    pub radius: Option<f64>,
    /// Box lower corner (m).
    #[serde(default)]
    pub min: Option<[f64; 3]>,
    /// Box upper corner (m).
    #[serde(default)]
    pub max: Option<[f64; 3]>,
    /// Spring stiffness per unit mass `k` (1/s²).
    pub stiffness: f64,
    /// Normal dashpot rate `γ` (1/s); default 0.
    #[serde(default)]
    pub damping: f64,
    /// Contact range `r₀` (m).
    pub cutoff: f64,
    /// Constant translation velocity (m/s); default static.
    #[serde(default)]
    pub velocity: Option<[f64; 3]>,
}

/// `[sdf_wall]` table.
#[derive(Deserialize, Clone, Debug, Default)]
#[serde(deny_unknown_fields)]
pub struct SdfWallConfig {
    /// Wall bodies.
    #[serde(default)]
    pub bodies: Vec<SdfWallBodyConfig>,
}

impl SdfWallBodyConfig {
    /// Build the runtime body (loads the STL, if any).
    pub fn build(&self) -> Result<SdfWallBody, String> {
        let law = WallContactLaw {
            stiffness: self.stiffness,
            damping: self.damping,
            cutoff: self.cutoff,
        };
        let need = |what: &str| format!("sdf_wall body '{}': shape '{}' needs `{what}`", self.name, self.shape);
        let sdf: Box<dyn SignedDistanceField + Send + Sync> = match self.shape.as_str() {
            "stl" => {
                let path = self.stl.as_ref().ok_or_else(|| need("stl"))?;
                let sign = match self.sign_method.as_deref().unwrap_or("pseudonormal") {
                    "pseudonormal" => SignMethod::Pseudonormal,
                    "winding_number" => SignMethod::WindingNumber,
                    other => return Err(format!("sdf_wall: unknown sign_method '{other}'")),
                };
                Box::new(load_stl_sdf(
                    path,
                    self.scale.unwrap_or(1.0),
                    self.translate.unwrap_or([0.0; 3]),
                    sign,
                )?)
            }
            "sphere" => Box::new(Sphere::new(
                self.center.ok_or_else(|| need("center"))?,
                self.radius.ok_or_else(|| need("radius"))?,
            )),
            "box" => Box::new(Box3::new(
                self.min.ok_or_else(|| need("min"))?,
                self.max.ok_or_else(|| need("max"))?,
            )),
            other => return Err(format!("sdf_wall body '{}': unknown shape '{other}'", self.name)),
        };
        Ok(SdfWallBody::new(
            self.name.clone(),
            sdf,
            law,
            self.velocity.unwrap_or([0.0; 3]),
        ))
    }
}

// ── Resource + system ────────────────────────────────────────────────────────

/// Per-body rank-local diagnostics. Reduce across ranks before reporting.
#[derive(Debug, Clone, Copy)]
pub struct SdfWallStats {
    /// Reaction force on the body (fluid → wall) at the latest step (N).
    pub force: [f64; 3],
    /// Time-integrated reaction `Σ F dt` since the start of the run (N·s).
    pub impulse: [f64; 3],
    /// Particles in contact at the latest step.
    pub n_contact: usize,
    /// Minimum signed distance of any particle evaluated within the contact
    /// range, over the whole run (`+∞` if none).
    pub min_distance: f64,
}

impl Default for SdfWallStats {
    fn default() -> Self {
        Self { force: [0.0; 3], impulse: [0.0; 3], n_contact: 0, min_distance: f64::INFINITY }
    }
}

/// All wall bodies plus elapsed simulation time and per-body diagnostics.
#[derive(Default)]
pub struct SdfWalls {
    /// Wall bodies.
    pub bodies: Vec<SdfWallBody>,
    /// Per-body rank-local diagnostics (same order as `bodies`).
    pub stats: Vec<SdfWallStats>,
    /// Simulation time of the latest force evaluation (s).
    pub time: f64,
}

impl SdfWalls {
    /// Construct from bodies.
    pub fn new(bodies: Vec<SdfWallBody>) -> Self {
        let stats = vec![SdfWallStats::default(); bodies.len()];
        Self { bodies, stats, time: 0.0 }
    }
}

/// Force-phase system: add wall contact forces to every free (non-boundary)
/// owned particle and accumulate the reactions. Runs after Verlet's
/// position update, so the wall pose is evaluated at the new time `t + dt`.
pub fn sph_sdf_wall_force(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    mut walls: ResMut<SdfWalls>,
) {
    if walls.bodies.is_empty() {
        return;
    }
    let sph = registry.expect::<SphAtom>("sph_sdf_wall_force");
    let dt = atoms.dt;
    walls.time += dt;
    let t = walls.time;
    let walls = &mut *walls;
    for s in walls.stats.iter_mut() {
        s.force = [0.0; 3];
        s.n_contact = 0;
    }
    let n = atoms.nlocal() as usize;
    for i in 0..n {
        if sph.is_boundary[i] > 0.5 {
            continue;
        }
        let x = atoms.pos[i];
        let v = atoms.vel[i];
        let m = atoms.mass[i];
        for (b, body) in walls.bodies.iter().enumerate() {
            if let Some((a, phi)) = body.contact(x, v, t) {
                let st = &mut walls.stats[b];
                st.min_distance = st.min_distance.min(phi);
                if a == [0.0; 3] {
                    continue;
                }
                st.n_contact += 1;
                for d in 0..3 {
                    let f = m * a[d];
                    atoms.force[i][d] += f;
                    st.force[d] -= f;
                }
            }
        }
    }
    for s in walls.stats.iter_mut() {
        for d in 0..3 {
            s.impulse[d] += s.force[d] * dt;
        }
    }
}

/// Registers `[[sdf_wall.bodies]]` and the Force-phase contact system.
pub struct SphSdfWallPlugin;

impl Plugin for SphSdfWallPlugin {
    fn build(&self, app: &mut App) {
        let cfg = Config::load::<SdfWallConfig>(app, "sdf_wall");
        let bodies = cfg
            .bodies
            .iter()
            .map(|b| b.build().unwrap_or_else(|e| panic!("{e}")))
            .collect();
        app.add_resource(SdfWalls::new(bodies));
        app.add_update_system(
            sph_sdf_wall_force.label("sph_sdf_wall"),
            ParticleSimScheduleSet::Force,
        );
    }
}

#[cfg(test)]
mod tests;

#[cfg(test)]
mod fleet_regression {
    use super::{SdfWallBody, Sphere, WallContactLaw};

    fn moving_sphere() -> SdfWallBody {
        SdfWallBody::new(
            "ball",
            Box::new(Sphere::new([0.0; 3], 1.0)),
            WallContactLaw { stiffness: 1.0, damping: 0.0, cutoff: 0.5 },
            [2.0, -4.0, 1.0],
        )
    }

    #[test]
    fn translated_sphere_returns_world_surface_point() {
        // At t = 0.5 the centre is (1, -2, 0.5); the +x pole is one radius away.
        let q = moving_sphere().query([2.25, -2.0, 0.5], 0.5).unwrap();
        assert_eq!(q.signed_distance, 0.25);
        assert_eq!(q.normal, [1.0, 0.0, 0.0]);
        assert_eq!(q.closest_point, [2.0, -2.0, 0.5]);
    }

    #[test]
    fn zero_time_preserves_input_surface_point() {
        let q = moving_sphere().query([1.25, 0.0, 0.0], 0.0).unwrap();
        assert_eq!(q.signed_distance, 0.25);
        assert_eq!(q.normal, [1.0, 0.0, 0.0]);
        assert_eq!(q.closest_point, [1.0, 0.0, 0.0]);
    }

    #[test]
    fn translated_surface_point_is_its_own_closest_point() {
        // At t = 1 the centre is (2, -4, 1); x is the negative y pole.
        let x = [2.0, -5.0, 1.0];
        let q = moving_sphere().query(x, 1.0).unwrap();
        assert_eq!(q.signed_distance, 0.0);
        assert_eq!(q.normal, [0.0, -1.0, 0.0]);
        assert_eq!(q.closest_point, x);
    }
}
