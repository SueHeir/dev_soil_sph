//! # Quaternion 3×3-inertia 6-DOF rigid-body plugin for `soil_sph_physics`
//!
//! Couples arbitrary rigid bodies (discretized as `is_boundary == 2.0` SPH
//! boundary particles) to the granular-continuum SPH pipeline.
//!
//! ## Equations of motion
//!
//! Each [`SphRigidBody`] carries total mass $M$, a general symmetric
//! positive-definite 3×3 body-frame inertia tensor $\mathbf{I}_b$ (allowing
//! non-diagonal products of inertia without principal-axis alignment), center
//! of mass position $\mathbf{X}$, linear velocity $\mathbf{V}$, unit
//! orientation quaternion $\mathbf{q} = [w, x, y, z]$ (mapping body frame to
//! world frame via $\mathbf{R}(\mathbf{q})$), and world-frame angular momentum
//! $\mathbf{L} = \mathbf{I}_w \boldsymbol{\omega}$ where
//! $\mathbf{I}_w = \mathbf{R}\,\mathbf{I}_b\,\mathbf{R}^\top$.
//!
//! Each step follows a kick-drift-kick Velocity-Verlet split:
//! 1. **`PostInitialIntegration`** ([`sph_rigid_body_initial_integrate`]):
//!    half-kick $\mathbf{V}^{n+1/2}$ and $\mathbf{L}^{n+1/2}$, drift
//!    $\mathbf{X}^{n+1} = \mathbf{X}^n + \Delta t\,\mathbf{V}^{n+1/2}$, advance
//!    $\mathbf{q}^{n+1}$ at constant $\mathbf{L}^{n+1/2}$ using 4th-order
//!    Runge-Kutta with unit-sphere renormalization, and reconstruct exact
//!    world positions, velocities, and accelerations for every attached
//!    `is_boundary == 2.0` particle before SOIL's `Exchange` / `Neighbor` pass.
//! 2. **`PreForce`** (`sph_boundary_extrapolate`):
//!    uses each particle's `boundary_acc` ($\mathbf{a}_w = \mathbf{A} +
//!    \boldsymbol{\alpha}\times\mathbf{r} + \boldsymbol{\omega}\times(\boldsymbol{\omega}\times\mathbf{r})$)
//!    in Adami et al. (2012) Eq. (27) hydrostatic pressure extrapolation.
//! 3. **`PostForce`** ([`sph_rigid_body_accumulate_forces`], before `sph_freeze`):
//!    reduces fluid reaction forces $\mathbf{F}_f = \sum_i \mathbf{f}_i$ and
//!    torques $\boldsymbol{\tau}_f = \sum_i (\mathbf{x}_i - \mathbf{X}) \times \mathbf{f}_i$
//!    across MPI ranks via Neumaier compensated summation + `CommResource`,
//!    adds gravity $M\mathbf{g}$ (if enabled) and any prescribed external
//!    force/torque, and updates instantaneous $(\mathbf{A}, \boldsymbol{\alpha})$.
//! 4. **`FinalIntegration`** ([`sph_rigid_body_final_integrate`]):
//!    completes the second half-kick for $\mathbf{V}^{n+1}$ and $\mathbf{L}^{n+1}$,
//!    recomputes $\boldsymbol{\omega}^{n+1} = \mathbf{I}_w^{-1}\mathbf{L}^{n+1}$,
//!    and synchronizes particle velocities and accelerations.

use grass_app::prelude::*;
use grass_scheduler::prelude::*;
use soil_core::{Atom, AtomDataRegistry, CommResource, Domain, ParticleSimScheduleSet};
use soil_sph_atom::SphAtom;

use crate::{neumaier_add, SphGravity};

// ── Quaternion & 3×3 matrix algebra (f64, zero-allocation) ───────────────────

/// Identity unit quaternion `[w, x, y, z] = [1, 0, 0, 0]`.
#[inline]
pub const fn quat_identity() -> [f64; 4] {
    [1.0, 0.0, 0.0, 0.0]
}

/// Normalize a quaternion to unit length. Falls back to identity if norm is zero.
#[inline]
pub fn quat_normalize(q: [f64; 4]) -> [f64; 4] {
    let n2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3];
    if n2 > 0.0 && n2.is_finite() {
        let inv = 1.0 / n2.sqrt();
        [q[0] * inv, q[1] * inv, q[2] * inv, q[3] * inv]
    } else {
        quat_identity()
    }
}

/// Hamilton product `a ⊗ b` for quaternions in `[w, x, y, z]` order.
#[inline]
pub fn quat_mul(a: [f64; 4], b: [f64; 4]) -> [f64; 4] {
    [
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
    ]
}

/// Quaternion conjugate `[w, -x, -y, -z]` (inverse for a unit quaternion).
#[inline]
pub const fn quat_conjugate(q: [f64; 4]) -> [f64; 4] {
    [q[0], -q[1], -q[2], -q[3]]
}

/// Unit quaternion representing a right-handed rotation by `angle` (rad) about `axis`.
#[inline]
pub fn quat_from_axis_angle(axis: [f64; 3], angle: f64) -> [f64; 4] {
    let n = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
    if n <= 0.0 {
        return quat_identity();
    }
    let half = 0.5 * angle;
    let s = half.sin() / n;
    quat_normalize([half.cos(), axis[0] * s, axis[1] * s, axis[2] * s])
}

/// Row-major 3×3 orthogonal rotation matrix `R(q)` mapping body vectors to world
/// vectors: `v_world = R(q) * v_body`.
#[inline]
pub fn quat_to_rot_matrix(q: [f64; 4]) -> [f64; 9] {
    let [w, x, y, z] = quat_normalize(q);
    let xx = x * x;
    let yy = y * y;
    let zz = z * z;
    let xy = x * y;
    let xz = x * z;
    let yz = y * z;
    let wx = w * x;
    let wy = w * y;
    let wz = w * z;
    [
        1.0 - 2.0 * (yy + zz),
        2.0 * (xy - wz),
        2.0 * (xz + wy),
        2.0 * (xy + wz),
        1.0 - 2.0 * (xx + zz),
        2.0 * (yz - wx),
        2.0 * (xz - wy),
        2.0 * (yz + wx),
        1.0 - 2.0 * (xx + yy),
    ]
}

/// Rotate a 3-vector `v` from body frame to world frame by unit quaternion `q`.
#[inline]
pub fn quat_rotate(q: [f64; 4], v: [f64; 3]) -> [f64; 3] {
    let r = quat_to_rot_matrix(q);
    mat3_vec(&r, v)
}

/// 3D vector cross product `a × b`.
#[inline]
pub fn vec3_cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// 3D vector dot product `a · b`.
#[inline]
pub fn vec3_dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Row-major 3×3 matrix-vector product `a * v`.
#[inline]
pub fn mat3_vec(a: &[f64; 9], v: [f64; 3]) -> [f64; 3] {
    [
        a[0] * v[0] + a[1] * v[1] + a[2] * v[2],
        a[3] * v[0] + a[4] * v[1] + a[5] * v[2],
        a[6] * v[0] + a[7] * v[1] + a[8] * v[2],
    ]
}

/// Row-major 3×3 matrix transpose `aᵀ`.
#[inline]
pub fn mat3_transpose(a: &[f64; 9]) -> [f64; 9] {
    [a[0], a[3], a[6], a[1], a[4], a[7], a[2], a[5], a[8]]
}

/// Row-major 3×3 matrix product `a * b`.
#[inline]
pub fn mat3_mul(a: &[f64; 9], b: &[f64; 9]) -> [f64; 9] {
    let mut c = [0.0; 9];
    for i in 0..3 {
        for j in 0..3 {
            c[i * 3 + j] =
                a[i * 3] * b[j] + a[i * 3 + 1] * b[3 + j] + a[i * 3 + 2] * b[6 + j];
        }
    }
    c
}

/// General 3×3 matrix inverse (cofactor expansion). Returns `None` if singular.
#[inline]
pub fn mat3_invert(m: &[f64; 9]) -> Option<[f64; 9]> {
    let c00 = m[4] * m[8] - m[5] * m[7];
    let c01 = m[5] * m[6] - m[3] * m[8];
    let c02 = m[3] * m[7] - m[4] * m[6];
    let det = m[0] * c00 + m[1] * c01 + m[2] * c02;
    if det.abs() <= 1.0e-30 || !det.is_finite() {
        return None;
    }
    let inv_det = 1.0 / det;
    Some([
        c00 * inv_det,
        (m[2] * m[7] - m[1] * m[8]) * inv_det,
        (m[1] * m[5] - m[2] * m[4]) * inv_det,
        c01 * inv_det,
        (m[0] * m[8] - m[2] * m[6]) * inv_det,
        (m[2] * m[3] - m[0] * m[5]) * inv_det,
        c02 * inv_det,
        (m[1] * m[6] - m[0] * m[7]) * inv_det,
        (m[0] * m[4] - m[1] * m[3]) * inv_det,
    ])
}

// ── Rigid-body state ─────────────────────────────────────────────────────────

/// A single 6-DOF rigid body with full 3×3 body-frame inertia tensor and unit
/// quaternion orientation.
#[derive(Clone, Debug)]
pub struct SphRigidBody {
    /// 1-based rigid body ID matching `SphAtom::rigid_body_id`.
    pub id: u32,
    /// Total mass `M` (kg). Strictly positive.
    pub mass: f64,
    /// Inverse mass `1 / M` (1/kg).
    pub inv_mass: f64,
    /// Full symmetric 3×3 inertia tensor in the body frame (kg·m², row-major).
    pub inertia_body: [f64; 9],
    /// Precomputed inverse of `inertia_body` (1/(kg·m²), row-major).
    pub inv_inertia_body: [f64; 9],
    /// Center-of-mass world position `X` (m).
    pub pos: [f64; 3],
    /// Center-of-mass world linear velocity `V` (m/s).
    pub vel: [f64; 3],
    /// Unit orientation quaternion `[w, x, y, z]` (body → world).
    pub quat: [f64; 4],
    /// World-frame angular velocity `ω` (rad/s).
    pub omega: [f64; 3],
    /// World-frame angular momentum `L = I_w ω` (kg·m²/s).
    pub ang_mom: [f64; 3],
    /// Center-of-mass world linear acceleration `A` (m/s²).
    pub acc: [f64; 3],
    /// World-frame angular acceleration `α` (rad/s²).
    pub alpha: [f64; 3],
    /// Total world force `F` (N) acting on the body this step (fluid + gravity + ext).
    pub force: [f64; 3],
    /// Total world torque `τ` (N·m) about COM this step (fluid + ext).
    pub torque: [f64; 3],
    /// Fluid/bed reaction force only (N), excluding gravity and `ext_force`.
    pub fluid_force: [f64; 3],
    /// Fluid/bed reaction torque about COM only (N·m), excluding `ext_torque`.
    pub fluid_torque: [f64; 3],
    /// Optional prescribed external force (N).
    pub ext_force: [f64; 3],
    /// Optional prescribed external torque about COM (N·m).
    pub ext_torque: [f64; 3],
    /// Whether `SphGravity` applies `M · g` to this body (default `true`).
    pub apply_gravity: bool,
    /// If `true`, motion is prescribed (kinematic: `V` and `ω` are held fixed
    /// while fluid reaction forces/torques are still recorded). Default `false`.
    pub kinematic: bool,
}

impl SphRigidBody {
    /// Construct a 6-DOF rigid body from explicit mass, full 3×3 body-frame
    /// inertia tensor, and initial kinematics.
    ///
    /// Panics if `mass <= 0` or `inertia_body` is singular.
    pub fn new(
        id: u32,
        mass: f64,
        inertia_body: [f64; 9],
        pos: [f64; 3],
        vel: [f64; 3],
        quat: [f64; 4],
        omega: [f64; 3],
    ) -> Self {
        assert!(mass > 0.0 && mass.is_finite(), "rigid body mass must be > 0");
        let inv_inertia_body =
            mat3_invert(&inertia_body).expect("rigid body 3x3 inertia tensor must be invertible");
        let q = quat_normalize(quat);
        let mut body = Self {
            id,
            mass,
            inv_mass: 1.0 / mass,
            inertia_body,
            inv_inertia_body,
            pos,
            vel,
            quat: q,
            omega,
            ang_mom: [0.0; 3],
            acc: [0.0; 3],
            alpha: [0.0; 3],
            force: [0.0; 3],
            torque: [0.0; 3],
            fluid_force: [0.0; 3],
            fluid_torque: [0.0; 3],
            ext_force: [0.0; 3],
            ext_torque: [0.0; 3],
            apply_gravity: true,
            kinematic: false,
        };
        body.sync_ang_mom_from_omega();
        body
    }

    /// Construct a 6-DOF rigid body by computing total mass, center of mass,
    /// and the full 3×3 parallel-axis inertia tensor
    /// `I_ab = Σ m_i (‖r_i‖² δ_ab − r_{i,a} r_{i,b})` directly from constituent
    /// particle positions and masses (with initial identity orientation).
    pub fn from_particles(
        id: u32,
        positions: &[[f64; 3]],
        masses: &[f64],
        vel: [f64; 3],
        omega: [f64; 3],
    ) -> Self {
        assert_eq!(
            positions.len(),
            masses.len(),
            "positions and masses must have equal length"
        );
        assert!(
            !positions.is_empty(),
            "rigid body requires at least one particle"
        );
        let mut total_m = 0.0;
        let mut com = [0.0; 3];
        for (p, &m) in positions.iter().zip(masses.iter()) {
            total_m += m;
            for d in 0..3 {
                com[d] += m * p[d];
            }
        }
        assert!(total_m > 0.0, "total rigid body mass must be > 0");
        for d in 0..3 {
            com[d] /= total_m;
        }
        let mut inertia = [0.0; 9];
        for (p, &m) in positions.iter().zip(masses.iter()) {
            let r = [p[0] - com[0], p[1] - com[1], p[2] - com[2]];
            let r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
            inertia[0] += m * (r2 - r[0] * r[0]);
            inertia[4] += m * (r2 - r[1] * r[1]);
            inertia[8] += m * (r2 - r[2] * r[2]);
            let ixy = -m * r[0] * r[1];
            let ixz = -m * r[0] * r[2];
            let iyz = -m * r[1] * r[2];
            inertia[1] += ixy;
            inertia[3] += ixy;
            inertia[2] += ixz;
            inertia[6] += ixz;
            inertia[5] += iyz;
            inertia[7] += iyz;
        }
        Self::new(id, total_m, inertia, com, vel, quat_identity(), omega)
    }

    /// Rotation matrix `R(q)` mapping body frame → world frame.
    #[inline]
    pub fn rotation_matrix(&self) -> [f64; 9] {
        quat_to_rot_matrix(self.quat)
    }

    /// World-frame inertia tensor `I_w = R I_b Rᵀ`.
    #[inline]
    pub fn world_inertia(&self) -> [f64; 9] {
        let r = self.rotation_matrix();
        let rt = mat3_transpose(&r);
        mat3_mul(&mat3_mul(&r, &self.inertia_body), &rt)
    }

    /// World-frame inverse inertia tensor `I_w⁻¹ = R I_b⁻¹ Rᵀ`.
    #[inline]
    pub fn world_inv_inertia(&self) -> [f64; 9] {
        let r = self.rotation_matrix();
        let rt = mat3_transpose(&r);
        mat3_mul(&mat3_mul(&r, &self.inv_inertia_body), &rt)
    }

    /// Compute world-frame angular velocity `ω = I_w⁻¹(q) L` at quaternion `q`.
    #[inline]
    fn omega_at(&self, q: [f64; 4], ang_mom: [f64; 3]) -> [f64; 3] {
        let r = quat_to_rot_matrix(q);
        let rt = mat3_transpose(&r);
        let l_body = mat3_vec(&rt, ang_mom);
        let w_body = mat3_vec(&self.inv_inertia_body, l_body);
        mat3_vec(&r, w_body)
    }

    /// Quaternion time derivative `q̇ = ½ [0, ω(q, L)] ⊗ q`.
    #[inline]
    fn quat_dot(&self, q: [f64; 4], ang_mom: [f64; 3]) -> [f64; 4] {
        let w = self.omega_at(q, ang_mom);
        let prod = quat_mul([0.0, w[0], w[1], w[2]], q);
        [0.5 * prod[0], 0.5 * prod[1], 0.5 * prod[2], 0.5 * prod[3]]
    }

    /// Recompute `ang_mom = I_w ω` from current `omega` and `quat`.
    #[inline]
    pub fn sync_ang_mom_from_omega(&mut self) {
        let iw = self.world_inertia();
        self.ang_mom = mat3_vec(&iw, self.omega);
    }

    /// Recompute `omega = I_w⁻¹ L` from current `ang_mom` and `quat`.
    #[inline]
    pub fn sync_omega_from_ang_mom(&mut self) {
        self.omega = self.omega_at(self.quat, self.ang_mom);
    }

    /// Update instantaneous linear acceleration `A = F / M` and world-frame
    /// angular acceleration `α = I_w⁻¹ (τ − ω × L)` from current `force`,
    /// `torque`, `omega`, and `ang_mom`.
    #[inline]
    pub fn update_accelerations(&mut self) {
        if self.kinematic {
            self.acc = [0.0; 3];
            self.alpha = [0.0; 3];
            return;
        }
        for d in 0..3 {
            self.acc[d] = self.force[d] * self.inv_mass;
        }
        let w_cross_l = vec3_cross(self.omega, self.ang_mom);
        let rhs = [
            self.torque[0] - w_cross_l[0],
            self.torque[1] - w_cross_l[1],
            self.torque[2] - w_cross_l[2],
        ];
        let iw_inv = self.world_inv_inertia();
        self.alpha = mat3_vec(&iw_inv, rhs);
    }

    /// Velocity-Verlet initial integration step:
    /// half-kick `V` and `L`, drift `X += dt * V`, and advance `quat` with
    /// 4th-order Runge-Kutta at constant `L^{n+1/2}` (preserving angular
    /// momentum to machine precision and rotational kinetic energy to `O(dt⁴)`).
    pub fn initial_integrate(&mut self, dt: f64) {
        if !self.kinematic {
            let half_dt = 0.5 * dt;
            for d in 0..3 {
                self.vel[d] += half_dt * self.force[d] * self.inv_mass;
                self.ang_mom[d] += half_dt * self.torque[d];
            }
        }
        // Position drift.
        for d in 0..3 {
            self.pos[d] += dt * self.vel[d];
        }
        // Orientation drift.
        if self.kinematic {
            // Constant prescribed ω: exact axis-angle exponential map.
            let w_mag = vec3_dot(self.omega, self.omega).sqrt();
            if w_mag > 0.0 {
                let dq = quat_from_axis_angle(self.omega, w_mag * dt);
                self.quat = quat_normalize(quat_mul(dq, self.quat));
            }
            self.sync_ang_mom_from_omega();
        } else {
            // RK4 quaternion integration at constant L^{n+1/2}.
            let l_mid = self.ang_mom;
            let q0 = self.quat;
            let k1 = self.quat_dot(q0, l_mid);
            let q1 = quat_normalize([
                q0[0] + 0.5 * dt * k1[0],
                q0[1] + 0.5 * dt * k1[1],
                q0[2] + 0.5 * dt * k1[2],
                q0[3] + 0.5 * dt * k1[3],
            ]);
            let k2 = self.quat_dot(q1, l_mid);
            let q2 = quat_normalize([
                q0[0] + 0.5 * dt * k2[0],
                q0[1] + 0.5 * dt * k2[1],
                q0[2] + 0.5 * dt * k2[2],
                q0[3] + 0.5 * dt * k2[3],
            ]);
            let k3 = self.quat_dot(q2, l_mid);
            let q3 = quat_normalize([
                q0[0] + dt * k3[0],
                q0[1] + dt * k3[1],
                q0[2] + dt * k3[2],
                q0[3] + dt * k3[3],
            ]);
            let k4 = self.quat_dot(q3, l_mid);
            self.quat = quat_normalize([
                q0[0] + (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]),
                q0[1] + (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]),
                q0[2] + (dt / 6.0) * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2]),
                q0[3] + (dt / 6.0) * (k1[3] + 2.0 * k2[3] + 2.0 * k3[3] + k4[3]),
            ]);
            self.sync_omega_from_ang_mom();
        }
    }

    /// Velocity-Verlet final integration step:
    /// complete second half-kick for `V` and `L`, recompute `ω = I_w⁻¹ L`, and
    /// refresh `(A, α)`.
    pub fn final_integrate(&mut self, dt: f64) {
        if !self.kinematic {
            let half_dt = 0.5 * dt;
            for d in 0..3 {
                self.vel[d] += half_dt * self.force[d] * self.inv_mass;
                self.ang_mom[d] += half_dt * self.torque[d];
            }
            self.sync_omega_from_ang_mom();
        }
        self.update_accelerations();
    }

    /// World position `X + R(q) r_body` of a body-fixed material point.
    #[inline]
    pub fn point_world_pos(&self, r_body: [f64; 3]) -> [f64; 3] {
        let r_w = quat_rotate(self.quat, r_body);
        [
            self.pos[0] + r_w[0],
            self.pos[1] + r_w[1],
            self.pos[2] + r_w[2],
        ]
    }

    /// World velocity `V + ω × (R(q) r_body)` of a body-fixed material point.
    #[inline]
    pub fn point_world_vel(&self, r_body: [f64; 3]) -> [f64; 3] {
        let r_w = quat_rotate(self.quat, r_body);
        let w_cross_r = vec3_cross(self.omega, r_w);
        [
            self.vel[0] + w_cross_r[0],
            self.vel[1] + w_cross_r[1],
            self.vel[2] + w_cross_r[2],
        ]
    }

    /// World acceleration `A + α × r + ω × (ω × r)` of a body-fixed material point
    /// (for Adami et al. 2012 Eq. 27 moving-wall pressure extrapolation).
    #[inline]
    pub fn point_world_acc(&self, r_body: [f64; 3]) -> [f64; 3] {
        let r_w = quat_rotate(self.quat, r_body);
        let alpha_cross_r = vec3_cross(self.alpha, r_w);
        let centripetal = vec3_cross(self.omega, vec3_cross(self.omega, r_w));
        [
            self.acc[0] + alpha_cross_r[0] + centripetal[0],
            self.acc[1] + alpha_cross_r[1] + centripetal[1],
            self.acc[2] + alpha_cross_r[2] + centripetal[2],
        ]
    }

    /// Translational kinetic energy `½ M ‖V‖²` (J).
    #[inline]
    pub fn translational_ke(&self) -> f64 {
        0.5 * self.mass * vec3_dot(self.vel, self.vel)
    }

    /// Rotational kinetic energy `½ ω · L` (J).
    #[inline]
    pub fn rotational_ke(&self) -> f64 {
        0.5 * vec3_dot(self.omega, self.ang_mom)
    }

    /// Total rigid-body kinetic energy `½ M ‖V‖² + ½ ω · L` (J).
    #[inline]
    pub fn kinetic_energy(&self) -> f64 {
        self.translational_ke() + self.rotational_ke()
    }

    /// Linear momentum `P = M V` (kg·m/s).
    #[inline]
    pub fn linear_momentum(&self) -> [f64; 3] {
        [
            self.mass * self.vel[0],
            self.mass * self.vel[1],
            self.mass * self.vel[2],
        ]
    }

    /// World-frame angular momentum `L = I_w ω` (kg·m²/s).
    #[inline]
    pub fn angular_momentum(&self) -> [f64; 3] {
        self.ang_mom
    }
}

// ── Resource ─────────────────────────────────────────────────────────────────

/// Resource holding all active 6-DOF rigid bodies in the simulation.
#[derive(Default, Clone, Debug)]
pub struct SphRigidBodies {
    /// Registered rigid bodies (1-based `id == index + 1`).
    pub bodies: Vec<SphRigidBody>,
}

impl SphRigidBodies {
    /// Empty rigid-body collection.
    pub fn new() -> Self {
        Self::default()
    }

    /// Register a rigid body, assigning its 1-based `id`, and return that `id`.
    pub fn add(&mut self, mut body: SphRigidBody) -> u32 {
        let id = (self.bodies.len() + 1) as u32;
        body.id = id;
        self.bodies.push(body);
        id
    }

    /// Look up a rigid body by its 1-based `id`.
    #[inline]
    pub fn get(&self, id: u32) -> Option<&SphRigidBody> {
        id.checked_sub(1).and_then(|idx| self.bodies.get(idx as usize))
    }

    /// Look up a mutable rigid body by its 1-based `id`.
    #[inline]
    pub fn get_mut(&mut self, id: u32) -> Option<&mut SphRigidBody> {
        id.checked_sub(1)
            .and_then(|idx| self.bodies.get_mut(idx as usize))
    }

    /// Attach a set of local particles (by index into `Atom`/`SphAtom`) to rigid
    /// body `id`. Marks them as driven rigid boundaries (`is_boundary = 2.0`),
    /// records their body-frame offsets `r_body = Rᵀ (x − X)`, and synchronizes
    /// their initial velocity and acceleration.
    pub fn attach_particles(
        &self,
        id: u32,
        atoms: &mut Atom,
        sph: &mut SphAtom,
        indices: &[usize],
    ) {
        let body = self
            .get(id)
            .expect("attach_particles: unknown rigid body id");
        let rt = mat3_transpose(&body.rotation_matrix());
        for &i in indices {
            let dr = [
                atoms.pos[i][0] - body.pos[0],
                atoms.pos[i][1] - body.pos[1],
                atoms.pos[i][2] - body.pos[2],
            ];
            let r_body = mat3_vec(&rt, dr);
            sph.is_boundary[i] = 2.0;
            sph.rigid_body_id[i] = id as f64;
            sph.rigid_body_offset[i] = r_body;
            let v = body.point_world_vel(r_body);
            let a = body.point_world_acc(r_body);
            atoms.vel[i] = v;
            sph.boundary_vel[i] = v;
            sph.boundary_acc[i] = a;
        }
    }
}

// ── Systems ──────────────────────────────────────────────────────────────────

/// `PostInitialIntegration` system: advance each 6-DOF rigid body's first
/// half-kick + position/quaternion drift, then overwrite attached particles'
/// `pos`, `vel`, `boundary_vel`, and `boundary_acc` before SOIL's `Exchange`
/// and `Neighbor` passes.
pub fn sph_rigid_body_initial_integrate(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    mut rigid_bodies: ResMut<SphRigidBodies>,
) {
    if rigid_bodies.bodies.is_empty() {
        return;
    }
    let dt = atoms.dt;
    for body in &mut rigid_bodies.bodies {
        body.initial_integrate(dt);
    }
    let mut sph = registry.expect_mut::<SphAtom>("sph_rigid_body_initial_integrate");
    let nlocal = atoms.nlocal() as usize;
    for i in 0..nlocal {
        let bid = sph.rigid_body_id[i];
        if bid <= 0.5 {
            continue;
        }
        let idx = (bid.round() as usize).saturating_sub(1);
        if let Some(body) = rigid_bodies.bodies.get(idx) {
            let r_body = sph.rigid_body_offset[i];
            let pos = body.point_world_pos(r_body);
            let vel = body.point_world_vel(r_body);
            let acc = body.point_world_acc(r_body);
            atoms.pos[i] = pos;
            atoms.vel[i] = vel;
            sph.boundary_vel[i] = vel;
            sph.boundary_acc[i] = acc;
        }
    }
}

/// `PostForce` system (runs `.before("sph_freeze")`): reduce fluid reaction
/// forces and torques about COM for every 6-DOF rigid body (using Neumaier
/// compensated summation + MPI `all_reduce_sum_f64`), add gravity and external
/// loads, and update instantaneous `(A, α)`.
pub fn sph_rigid_body_accumulate_forces(
    domain: Res<Domain>,
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    comm: Res<CommResource>,
    gravity: Res<SphGravity>,
    mut rigid_bodies: ResMut<SphRigidBodies>,
) {
    let nb = rigid_bodies.bodies.len();
    if nb == 0 {
        return;
    }
    let sph = registry.expect::<SphAtom>("sph_rigid_body_accumulate_forces");
    let nlocal = atoms.nlocal() as usize;

    let periodic = domain.periodic_flags();
    let any_periodic = periodic.iter().any(|&p| p);

    // Small stack-like Vecs sized to number of rigid bodies (typically 1–16).
    let mut f_sum = vec![[0.0f64; 3]; nb];
    let mut f_comp = vec![[0.0f64; 3]; nb];
    let mut t_sum = vec![[0.0f64; 3]; nb];
    let mut t_comp = vec![[0.0f64; 3]; nb];

    for i in 0..nlocal {
        let bid = sph.rigid_body_id[i];
        if bid <= 0.5 {
            continue;
        }
        let idx = (bid.round() as usize).saturating_sub(1);
        if idx >= nb {
            continue;
        }
        let fi = atoms.force[i];
        let body = &rigid_bodies.bodies[idx];
        let com = body.pos;
        let mut r = [
            atoms.pos[i][0] - com[0],
            atoms.pos[i][1] - com[1],
            atoms.pos[i][2] - com[2],
        ];
        if any_periodic {
            // A wide body's correct image can be more than half a box from its COM.
            let expected = body.point_world_pos(sph.rigid_body_offset[i]);
            for d in 0..3 {
                if periodic[d] {
                    let length = domain.size[d];
                    let images = ((expected[d] - atoms.pos[i][d]) / length).round();
                    if images != 0.0 {
                        r[d] = (atoms.pos[i][d] + images * length) - com[d];
                    }
                }
            }
        }
        let tau = vec3_cross(r, fi);
        for d in 0..3 {
            neumaier_add(&mut f_sum[idx][d], &mut f_comp[idx][d], fi[d]);
            neumaier_add(&mut t_sum[idx][d], &mut t_comp[idx][d], tau[d]);
        }
    }

    let g = gravity.g;
    for idx in 0..nb {
        let mut ff = [0.0; 3];
        let mut ft = [0.0; 3];
        for d in 0..3 {
            ff[d] = comm.0.all_reduce_sum_f64(f_sum[idx][d] + f_comp[idx][d]);
            ft[d] = comm.0.all_reduce_sum_f64(t_sum[idx][d] + t_comp[idx][d]);
        }
        let body = &mut rigid_bodies.bodies[idx];
        body.fluid_force = ff;
        body.fluid_torque = ft;
        for d in 0..3 {
            let fg = if body.apply_gravity {
                body.mass * g[d]
            } else {
                0.0
            };
            body.force[d] = ff[d] + fg + body.ext_force[d];
            body.torque[d] = ft[d] + body.ext_torque[d];
        }
        body.update_accelerations();
    }
}

/// `FinalIntegration` system: complete the second velocity and angular-momentum
/// half-kick for each 6-DOF rigid body and synchronize attached particles'
/// `vel`, `boundary_vel`, and `boundary_acc`.
pub fn sph_rigid_body_final_integrate(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    mut rigid_bodies: ResMut<SphRigidBodies>,
) {
    if rigid_bodies.bodies.is_empty() {
        return;
    }
    let dt = atoms.dt;
    for body in &mut rigid_bodies.bodies {
        body.final_integrate(dt);
    }
    let mut sph = registry.expect_mut::<SphAtom>("sph_rigid_body_final_integrate");
    let nlocal = atoms.nlocal() as usize;
    for i in 0..nlocal {
        let bid = sph.rigid_body_id[i];
        if bid <= 0.5 {
            continue;
        }
        let idx = (bid.round() as usize).saturating_sub(1);
        if let Some(body) = rigid_bodies.bodies.get(idx) {
            let r_body = sph.rigid_body_offset[i];
            let vel = body.point_world_vel(r_body);
            let acc = body.point_world_acc(r_body);
            atoms.vel[i] = vel;
            sph.boundary_vel[i] = vel;
            sph.boundary_acc[i] = acc;
        }
    }
}

// ── Plugin ───────────────────────────────────────────────────────────────────

/// Registers the quaternion 3×3-inertia 6-DOF rigid-body coupling systems.
///
/// Add after [`SphPhysicsPlugin`](crate::SphPhysicsPlugin) (or alongside
/// `SphDefaultPlugins`):
/// ```rust,ignore
/// app.add_plugins(CorePlugins)
///    .add_plugins(SphDefaultPlugins)
///    .add_plugins(SphRigidBodyPlugin);
/// ```
pub struct SphRigidBodyPlugin;

impl Plugin for SphRigidBodyPlugin {
    fn provides(&self) -> Vec<&str> {
        vec!["sph_rigid_body"]
    }

    fn requires(&self) -> Vec<&str> {
        vec!["sph_forces"]
    }

    fn build(&self, app: &mut App) {
        if app.get_resource_ref::<SphRigidBodies>().is_none() {
            app.add_resource(SphRigidBodies::new());
        }
        app.add_update_system(
            sph_rigid_body_initial_integrate.label("sph_rb_init_integ"),
            ParticleSimScheduleSet::PostInitialIntegration,
        )
        .add_update_system(
            sph_rigid_body_accumulate_forces
                .label("sph_rb_forces")
                .before("sph_freeze"),
            ParticleSimScheduleSet::PostForce,
        )
        .add_update_system(
            sph_rigid_body_final_integrate.label("sph_rb_final_integ"),
            ParticleSimScheduleSet::FinalIntegration,
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quat_rotation_matrix_is_proper_orthogonal() {
        let q = quat_from_axis_angle([1.0, 2.0, -0.5], 1.234);
        let r = quat_to_rot_matrix(q);
        let rt = mat3_transpose(&r);
        let prod = mat3_mul(&rt, &r);
        for i in 0..3 {
            for j in 0..3 {
                let expect = if i == j { 1.0 } else { 0.0 };
                assert!(
                    (prod[i * 3 + j] - expect).abs() < 1e-14,
                    "R^T R[{i},{j}] = {}",
                    prod[i * 3 + j]
                );
            }
        }
        // det(R) == +1
        let det = r[0] * (r[4] * r[8] - r[5] * r[7])
            - r[1] * (r[3] * r[8] - r[5] * r[6])
            + r[2] * (r[3] * r[7] - r[4] * r[6]);
        assert!((det - 1.0).abs() < 1e-14, "det(R) = {det}");
    }

    #[test]
    fn from_particles_computes_exact_mass_com_and_full_3x3_inertia() {
        // Asymmetric 4-particle cluster with non-zero off-diagonal products of inertia.
        let positions = [
            [1.0, 0.0, 0.0],
            [0.0, 2.0, 0.0],
            [0.0, 0.0, 3.0],
            [1.0, 2.0, 3.0],
        ];
        let masses = [1.0, 2.0, 3.0, 4.0];
        let body = SphRigidBody::from_particles(1, &positions, &masses, [0.0; 3], [0.0; 3]);
        assert!((body.mass - 10.0).abs() < 1e-14);
        // COM = [(1+4)/10, (4+8)/10, (9+12)/10] = [0.5, 1.2, 2.1]
        assert!((body.pos[0] - 0.5).abs() < 1e-14);
        assert!((body.pos[1] - 1.2).abs() < 1e-14);
        assert!((body.pos[2] - 2.1).abs() < 1e-14);
        // Verify symmetry and non-zero off-diagonal entries.
        assert!((body.inertia_body[1] - body.inertia_body[3]).abs() < 1e-14);
        assert!((body.inertia_body[2] - body.inertia_body[6]).abs() < 1e-14);
        assert!((body.inertia_body[5] - body.inertia_body[7]).abs() < 1e-14);
        assert!(body.inertia_body[1].abs() > 0.1, "expected non-zero I_xy");
        // I * I^-1 = Identity
        let prod = mat3_mul(&body.inertia_body, &body.inv_inertia_body);
        for i in 0..3 {
            for j in 0..3 {
                let expect = if i == j { 1.0 } else { 0.0 };
                assert!((prod[i * 3 + j] - expect).abs() < 1e-13);
            }
        }
    }

    #[test]
    fn torque_free_asymmetric_3x3_inertia_conserves_ang_mom_energy_and_rigidity() {
        // Construct an asymmetric 3x3 inertia tensor with non-zero off-diagonal terms
        // by rotating a principal-axis tensor I_diag = diag(0.4, 1.1, 2.3) into a
        // tilted body frame.
        let q_tilt = quat_from_axis_angle([1.0, -0.7, 0.4], 0.85);
        let r_tilt = quat_to_rot_matrix(q_tilt);
        let rt_tilt = mat3_transpose(&r_tilt);
        let i_diag = [0.4, 0.0, 0.0, 0.0, 1.1, 0.0, 0.0, 0.0, 2.3];
        let i_body = mat3_mul(&mat3_mul(&r_tilt, &i_diag), &rt_tilt);
        assert!(i_body[1].abs() > 0.05, "must test genuinely non-diagonal 3x3 inertia");

        let mut body = SphRigidBody::new(
            1,
            3.5,
            i_body,
            [0.1, -0.2, 0.3],
            [0.5, -0.3, 0.2],
            quat_identity(),
            [1.2, 4.5, -0.9], // tumbles near intermediate axis
        );
        body.apply_gravity = false;

        let l0 = body.angular_momentum();
        let l0_mag = vec3_dot(l0, l0).sqrt();
        let ke0 = body.kinetic_energy();
        let p0 = body.linear_momentum();
        let r_a = [0.15, -0.08, 0.12];
        let r_b = [-0.09, 0.14, -0.05];
        let d0 = {
            let xa = body.point_world_pos(r_a);
            let xb = body.point_world_pos(r_b);
            let dx = [xa[0] - xb[0], xa[1] - xb[1], xa[2] - xb[2]];
            vec3_dot(dx, dx).sqrt()
        };

        let dt = 1.0e-4;
        for _ in 0..10_000 {
            body.initial_integrate(dt);
            body.final_integrate(dt);
        }

        // Linear momentum & angular momentum conserved to machine precision.
        let l1 = body.angular_momentum();
        let dl = [l1[0] - l0[0], l1[1] - l0[1], l1[2] - l0[2]];
        let rel_l = vec3_dot(dl, dl).sqrt() / l0_mag;
        assert!(rel_l < 1e-13, "angular momentum drift {rel_l:.3e}");

        let p1 = body.linear_momentum();
        for d in 0..3 {
            assert!((p1[d] - p0[d]).abs() < 1e-13);
        }

        // Total kinetic energy conserved to O(dt^4).
        let ke1 = body.kinetic_energy();
        let rel_ke = (ke1 - ke0).abs() / ke0;
        assert!(rel_ke < 1e-10, "kinetic energy drift {rel_ke:.3e}");

        // Quaternion stays unit length.
        let qn = (body.quat[0].powi(2)
            + body.quat[1].powi(2)
            + body.quat[2].powi(2)
            + body.quat[3].powi(2))
        .sqrt();
        assert!((qn - 1.0).abs() < 1e-14, "quat norm {qn}");

        // Inter-particle distance strictly preserved (rigid geometry).
        let xa = body.point_world_pos(r_a);
        let xb = body.point_world_pos(r_b);
        let dx = [xa[0] - xb[0], xa[1] - xb[1], xa[2] - xb[2]];
        let d1 = vec3_dot(dx, dx).sqrt();
        assert!((d1 - d0).abs() < 1e-14, "rigidity drift {}", (d1 - d0).abs());
    }

    #[test]
    fn free_fall_and_constant_torque_satisfy_energy_and_work_theorem() {
        let i_body = [0.5, 0.0, 0.0, 0.0, 0.8, 0.0, 0.0, 0.0, 1.2];
        let m = 2.0;
        let g = -9.81;
        let tau_z = 0.6;
        let mut body = SphRigidBody::new(
            1,
            m,
            i_body,
            [0.0, 0.0, 5.0],
            [0.0, 0.0, 1.0],
            quat_identity(),
            [0.0, 0.0, 0.5],
        );
        body.force = [0.0, 0.0, m * g];
        body.torque = [0.0, 0.0, tau_z];
        body.update_accelerations();

        let e_mech0 = body.translational_ke() - m * g * body.pos[2];
        let ke_rot0 = body.rotational_ke();
        let dt = 1.0e-4;
        let nsteps = 5_000;
        let mut rot_work = 0.0;
        for _ in 0..nsteps {
            let w0 = body.omega[2];
            body.initial_integrate(dt);
            body.final_integrate(dt);
            let w1 = body.omega[2];
            rot_work += tau_z * 0.5 * (w0 + w1) * dt;
        }
        let t = nsteps as f64 * dt;
        // Exact parabola: z(t) = 5 + 1*t + 0.5*g*t^2
        let z_exact = 5.0 + 1.0 * t + 0.5 * g * t * t;
        assert!((body.pos[2] - z_exact).abs() < 1e-12);
        // Exact mechanical energy conservation for constant gravity.
        let e_mech1 = body.translational_ke() - m * g * body.pos[2];
        assert!((e_mech1 - e_mech0).abs() < 1e-11);
        // Rotational work-energy theorem: ΔKE_rot == ∫ τ·ω dt.
        let dke_rot = body.rotational_ke() - ke_rot0;
        assert!((dke_rot - rot_work).abs() < 1e-12);
    }
}
