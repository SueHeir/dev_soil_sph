//! Analytical sphere/plane contact parity gates for the SDF wall.
//!
//! Every STL surface here goes through the real binary-STL writer and reader
//! (`field_geom::to_binary_stl` → disk → `load_stl_sdf`), so the parity being
//! tested is "STL file → MeshSdf → contact force" against closed forms and
//! analytic SDFs, not mesh-object shortcuts.

use super::*;
use field_geom::{box_mesh, closest_point_on_triangle, icosphere_mesh, to_binary_stl};

const R0: f64 = 0.004;

/// Unique per call: tests run in parallel threads of one process and several
/// round-trip the same mesh name, so pid alone lets one test delete another's file.
fn scratch_path(name: &str) -> std::path::PathBuf {
    static SEQ: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let seq = SEQ.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let dir = std::env::temp_dir().join("soil_sph_sdf_wall_tests");
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(format!("{}_{}_{}.stl", name, std::process::id(), seq))
}

fn stl_roundtrip(mesh: &TriangleMesh, name: &str) -> MeshSdf {
    let path = scratch_path(name);
    std::fs::write(&path, to_binary_stl(mesh, name)).unwrap();
    let sdf = load_stl_sdf(&path, 1.0, [0.0; 3], SignMethod::Pseudonormal).unwrap();
    let _ = std::fs::remove_file(&path);
    sdf
}

fn law(k: f64, gamma: f64) -> WallContactLaw {
    WallContactLaw { stiffness: k, damping: gamma, cutoff: R0 }
}

/// Floor slab whose top face is the plane `z = 0`, far wider than any test point.
fn floor_mesh() -> TriangleMesh {
    box_mesh([-1.0, -1.0, -0.5], [1.0, 1.0, 0.0])
}

fn floor_box() -> Box3 {
    Box3::new([-1.0, -1.0, -0.5], [1.0, 1.0, 0.0])
}

struct Traj {
    min_phi: f64,
    x: [f64; 3],
    v: [f64; 3],
    contact_time: f64,
}

/// Velocity-Verlet (kick-drift-kick, the `soil_verlet` scheme: the force is
/// evaluated at the new position with the half-step velocity) for a single
/// particle against one wall body under a constant body acceleration `g`.
fn simulate(body: &SdfWallBody, x0: [f64; 3], v0: [f64; 3], g: [f64; 3], dt: f64, steps: usize) -> Traj {
    let mut x = x0;
    let mut v = v0;
    let mut a = g;
    let mut t = 0.0;
    let mut min_phi = f64::INFINITY;
    let mut contact_time = 0.0;
    for _ in 0..steps {
        for d in 0..3 {
            v[d] += 0.5 * dt * a[d];
            x[d] += dt * v[d];
        }
        t += dt;
        a = g;
        if let Some((aw, phi)) = body.contact(x, v, t) {
            min_phi = min_phi.min(phi);
            if aw != [0.0; 3] {
                contact_time += dt;
            }
            for d in 0..3 {
                a[d] += aw[d];
            }
        }
        for d in 0..3 {
            v[d] += 0.5 * dt * a[d];
        }
    }
    Traj { min_phi, x, v, contact_time }
}

fn norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn angle(a: [f64; 3], b: [f64; 3]) -> f64 {
    let c = (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) / (norm(a) * norm(b));
    c.clamp(-1.0, 1.0).acos()
}

/// Largest radial gap between the inscribed icosphere and its sphere:
/// `R − min_f dist(centre, facet)`. The mesh solid lies between the spheres of
/// radius `R − s` and `R`, so `|φ_mesh − φ_sphere| ≤ s` everywhere.
fn icosphere_sagitta(mesh: &TriangleMesh, c: [f64; 3], r: f64) -> f64 {
    let mut dmin = f64::INFINITY;
    for t in 0..mesh.triangle_count() {
        let [a, b, cc] = mesh.triangle_vertices(t);
        let p = closest_point_on_triangle(c, a, b, cc).point;
        dmin = dmin.min(norm([p[0] - c[0], p[1] - c[1], p[2] - c[2]]));
    }
    r - dmin
}

// ── Law ──────────────────────────────────────────────────────────────────────

#[test]
fn law_is_inactive_beyond_cutoff_and_never_attractive() {
    let l = law(1.0e6, 1.0e4);
    assert!(l.accel(R0, [0.0, 0.0, 1.0], [0.0; 3]).is_none());
    assert!(l.accel(R0 + 1e-9, [0.0, 0.0, 1.0], [0.0; 3]).is_none());
    // Fast separation: spring − dashpot < 0 → clamped to zero, not pulled back.
    let a = l.accel(0.9 * R0, [0.0, 0.0, 1.0], [0.0, 0.0, 10.0]).unwrap();
    assert_eq!(a, [0.0; 3]);
    // Pure spring at rest: k (r0 − φ) along n.
    let a = l.accel(0.25 * R0, [0.0, 1.0, 0.0], [0.0; 3]).unwrap();
    assert!((a[1] - 1.0e6 * 0.75 * R0).abs() < 1e-9 && a[0] == 0.0 && a[2] == 0.0);
}

// ── Plane parity ─────────────────────────────────────────────────────────────

#[test]
fn stl_plane_sdf_matches_analytic_halfspace() {
    let sdf = stl_roundtrip(&floor_mesh(), "floor");
    let mut worst_d = 0.0f64;
    let mut worst_n = 0.0f64;
    for ix in 0..11 {
        for iy in 0..11 {
            for iz in 0..13 {
                let p = [
                    -0.5 + 0.1 * ix as f64 + 0.0123,
                    -0.5 + 0.1 * iy as f64 - 0.0071,
                    -0.002 + 0.0005 * iz as f64,
                ];
                let q = sdf.query(p);
                worst_d = worst_d.max((q.signed_distance - p[2]).abs());
                worst_n = worst_n.max(norm([q.normal[0], q.normal[1], q.normal[2] - 1.0]));
            }
        }
    }
    assert!(worst_d < 1e-12, "plane distance parity {worst_d:e}");
    assert!(worst_n < 1e-12, "plane normal parity {worst_n:e}");
}

#[test]
fn elastic_plane_bounce_matches_closed_form_and_analytic_box() {
    let k = 1.0e6; // ω = 1000 rad/s
    let v0 = 0.5;
    let l = law(k, 0.0);
    let stl = SdfWallBody::new("floor", Box::new(stl_roundtrip(&floor_mesh(), "bounce")), l, [0.0; 3]);
    let ana = SdfWallBody::new("floor", Box::new(floor_box()), l, [0.0; 3]);
    let x0 = [0.1, -0.2, 0.01];
    let (dt, steps) = (1.0e-6, 40_000);
    let ts = simulate(&stl, x0, [0.0, 0.0, -v0], [0.0; 3], dt, steps);
    let ta = simulate(&ana, x0, [0.0, 0.0, -v0], [0.0; 3], dt, steps);

    // STL vs analytic: identical trajectory (flat facets are exact).
    for d in 0..3 {
        assert!((ts.x[d] - ta.x[d]).abs() < 1e-12 && (ts.v[d] - ta.v[d]).abs() < 1e-12);
    }
    // Closed form: max penetration v0/√k, elastic exit +v0, duration π/√k.
    let pen = R0 - ts.min_phi;
    let pen_exact = l.elastic_max_penetration(v0);
    assert!((pen - pen_exact).abs() / pen_exact < 1e-3, "penetration {pen} vs {pen_exact}");
    assert!((ts.v[2] - v0).abs() / v0 < 1e-6, "exit vz {}", ts.v[2]);
    // Facet normals are computed in floating point: tangential leakage is roundoff only.
    assert!(ts.v[0].abs() < 1e-12 * v0 && ts.v[1].abs() < 1e-12 * v0, "tangential {:e} {:e}", ts.v[0], ts.v[1]);
    let tc = l.elastic_contact_time();
    assert!((ts.contact_time - tc).abs() / tc < 2e-3, "contact {} vs {tc}", ts.contact_time);
}

#[test]
fn damped_particle_rests_at_r0_minus_g_over_k_on_stl_plane() {
    let k = 1.0e4; // ω = 100 rad/s
    let gamma = 100.0; // ζ = 0.5
    let g = 9.81;
    let l = law(k, gamma);
    let stl = SdfWallBody::new("floor", Box::new(stl_roundtrip(&floor_mesh(), "rest")), l, [0.0; 3]);
    let t = simulate(&stl, [0.0, 0.0, 0.006], [0.0; 3], [0.0, 0.0, -g], 1.0e-5, 200_000);
    let z_exact = l.rest_distance(g);
    assert!((t.x[2] - z_exact).abs() < 1e-9 * R0.max(z_exact), "rest z {} vs {z_exact}", t.x[2]);
    assert!(norm(t.v) < 1e-9);
}

#[test]
fn translating_stl_plane_is_galilean_invariant() {
    // Plane rising at u = 0.5 m/s into a particle at rest ≡ particle hitting a
    // static plane at 0.5 m/s: elastic exit velocity in the lab frame = 2u.
    let u = 0.5;
    let l = law(1.0e6, 0.0);
    let body = SdfWallBody::new("piston", Box::new(stl_roundtrip(&floor_mesh(), "piston")), l, [0.0, 0.0, u]);
    let t = simulate(&body, [0.0, 0.0, 0.01], [0.0; 3], [0.0; 3], 1.0e-6, 40_000);
    assert!((t.v[2] - 2.0 * u).abs() / u < 1e-6, "lab exit vz {}", t.v[2]);
    assert!(((R0 - t.min_phi) - l.elastic_max_penetration(u)).abs() / l.elastic_max_penetration(u) < 1e-3);
}

// ── Sphere parity ────────────────────────────────────────────────────────────

const C: [f64; 3] = [0.02, -0.01, 0.03];
const R: f64 = 0.05;

/// (distance error, normal angle error, sagitta bound) over a shell of points
/// `φ ∈ [−r0/2, r0]` around the sphere, STL icosphere vs analytic sphere.
fn sphere_sdf_errors(sub: u32) -> (f64, f64, f64) {
    let mesh = icosphere_mesh(C, R, sub);
    let sag = icosphere_sagitta(&mesh, C, R);
    let sdf = stl_roundtrip(&mesh, &format!("ico{sub}"));
    let ana = Sphere::new(C, R);
    let (mut ed, mut en) = (0.0f64, 0.0f64);
    // Deterministic quasi-uniform directions (golden-spiral), several radii.
    let ndir = 2000;
    let ga = std::f64::consts::PI * (3.0 - 5.0f64.sqrt());
    for i in 0..ndir {
        let z = 1.0 - 2.0 * (i as f64 + 0.5) / ndir as f64;
        let rr = (1.0 - z * z).sqrt();
        let th = ga * i as f64;
        let dir = [rr * th.cos(), rr * th.sin(), z];
        for j in 0..4 {
            let phi = -0.5 * R0 + 0.5 * R0 * j as f64;
            let p = [C[0] + (R + phi) * dir[0], C[1] + (R + phi) * dir[1], C[2] + (R + phi) * dir[2]];
            let qm = sdf.query(p);
            let qa = ana.query(p);
            ed = ed.max((qm.signed_distance - qa.signed_distance).abs());
            if phi > 0.0 {
                en = en.max(angle(qm.normal, qa.normal));
            }
        }
    }
    (ed, en, sag)
}

#[test]
fn stl_icosphere_sdf_converges_to_analytic_sphere_within_sagitta_bound() {
    let mut prev: Option<(f64, f64)> = None;
    for sub in 2..=5 {
        let (ed, en, sag) = sphere_sdf_errors(sub);
        eprintln!("icosphere sub={sub}: max|Δφ|={ed:.3e} (sagitta bound {sag:.3e}), max normal angle={en:.3e} rad");
        // Rigorous: the inscribed mesh solid is sandwiched between spheres of
        // radius R − s and R.
        assert!(ed <= sag * (1.0 + 1e-9) + 1e-14, "sub={sub}: |Δφ| {ed:e} > sagitta {sag:e}");
        if let Some((pd, pn)) = prev {
            // Second-order distance, first-order normal convergence per halving of facet size.
            assert!(pd / ed > 3.0, "sub={sub}: distance ratio {}", pd / ed);
            assert!(pn / en > 1.6, "sub={sub}: normal ratio {}", pn / en);
        }
        prev = Some((ed, en));
    }
}

/// Exit velocity of an elastic particle fired along −z at impact parameter `b`.
fn sphere_bounce(body: &SdfWallBody, b: f64, v0: f64) -> Traj {
    let x0 = [C[0] + b, C[1], C[2] + R + 2.0 * R0];
    simulate(body, x0, [0.0, 0.0, -v0], [0.0; 3], 1.0e-6, 30_000)
}

#[test]
fn elastic_sphere_bounce_stl_matches_analytic_sphere_and_converges() {
    let k = 1.0e6;
    let v0 = 0.5;
    let l = law(k, 0.0);
    let ana = SdfWallBody::new("sphere", Box::new(Sphere::new(C, R)), l, [0.0; 3]);
    let impacts = [0.0, 0.3 * R, 0.6 * R, 0.85 * R];
    let ref_traj: Vec<Traj> = impacts.iter().map(|&b| sphere_bounce(&ana, b, v0)).collect();
    // Analytic sphere: exit speed = v0 (elastic) and head-on penetration v0/√k.
    for t in &ref_traj {
        assert!((norm(t.v) - v0).abs() / v0 < 1e-4, "analytic exit speed {}", norm(t.v));
    }
    let pen0 = R0 - ref_traj[0].min_phi;
    assert!((pen0 - l.elastic_max_penetration(v0)).abs() / l.elastic_max_penetration(v0) < 1e-3);

    let mut prev = f64::INFINITY;
    for sub in 3..=5 {
        let (_, en, _) = sphere_sdf_errors(sub);
        let mesh = icosphere_mesh(C, R, sub);
        let stl = SdfWallBody::new("sphere", Box::new(stl_roundtrip(&mesh, &format!("bounce{sub}"))), l, [0.0; 3]);
        let mut worst = 0.0f64;
        for (&b, r) in impacts.iter().zip(&ref_traj) {
            let t = sphere_bounce(&stl, b, v0);
            assert!((norm(t.v) - v0).abs() / v0 < 1e-4, "STL exit speed {}", norm(t.v));
            let dv = norm([t.v[0] - r.v[0], t.v[1] - r.v[1], t.v[2] - r.v[2]]) / v0;
            worst = worst.max(dv);
        }
        eprintln!("sphere bounce sub={sub}: max |Δv_exit|/v0 = {worst:.3e} (normal-error band 2·ε_n = {:.3e})", 2.0 * en);
        // A normal error ε rotates the reflected velocity by at most 2ε.
        assert!(worst <= 2.0 * en, "sub={sub}: |Δv|/v0 {worst:e} > 2·ε_n {:e}", 2.0 * en);
        assert!(worst < prev, "sub={sub}: exit-velocity parity did not improve");
        prev = worst;
    }
}

// ── Robustness ───────────────────────────────────────────────────────────────

#[test]
fn open_stl_is_rejected_for_pseudonormal_and_accepted_for_winding_number() {
    let full = floor_mesh();
    let tris: Vec<[[f64; 3]; 3]> = (1..full.triangle_count()).map(|t| full.triangle_vertices(t)).collect();
    let open = TriangleMesh::from_triangles(&tris);
    let path = scratch_path("open");
    std::fs::write(&path, to_binary_stl(&open, "open")).unwrap();
    assert!(load_stl_sdf(&path, 1.0, [0.0; 3], SignMethod::Pseudonormal).is_err());
    assert!(load_stl_sdf(&path, 1.0, [0.0; 3], SignMethod::WindingNumber).is_ok());
    let _ = std::fs::remove_file(&path);
}

#[test]
fn config_builds_all_shapes() {
    let path = scratch_path("cfg");
    std::fs::write(&path, to_binary_stl(&floor_mesh(), "cfg")).unwrap();
    let text = format!(
        r#"
[[bodies]]
name = "floor"
shape = "stl"
stl = "{}"
stiffness = 1.0e4
cutoff = 0.004
[[bodies]]
name = "ball"
shape = "sphere"
center = [0.0, 0.0, 0.2]
radius = 0.05
stiffness = 1.0e4
damping = 10.0
cutoff = 0.004
velocity = [0.0, 0.0, -1.0]
[[bodies]]
name = "block"
shape = "box"
min = [0.0, 0.0, 0.0]
max = [1.0, 1.0, 1.0]
stiffness = 1.0e4
cutoff = 0.004
"#,
        path.display()
    );
    let cfg: SdfWallConfig = toml_lite(&text);
    let bodies: Vec<SdfWallBody> = cfg.bodies.iter().map(|b| b.build().unwrap()).collect();
    assert_eq!(bodies.len(), 3);
    let q = bodies[0].query([0.0, 0.0, 0.001], 0.0).unwrap();
    assert!((q.signed_distance - 0.001).abs() < 1e-12);
    // Translating sphere: at t = 0.1 s its centre is at z = 0.1.
    let q = bodies[1].query([0.0, 0.0, 0.152], 0.1).unwrap();
    assert!((q.signed_distance - 0.002).abs() < 1e-12);
    let _ = std::fs::remove_file(&path);
}

fn toml_lite(text: &str) -> SdfWallConfig {
    let table: toml::Table = text.parse().unwrap();
    toml::Value::Table(table).try_into().unwrap()
}
