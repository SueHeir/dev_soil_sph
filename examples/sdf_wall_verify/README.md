# `sdf_wall_verify` — STL / signed-distance-field solid walls

Verification of [`soil_sph_sdf_wall`](../../crates/soil_sph_sdf_wall): an
arbitrary closed STL surface (or an analytic sphere/box) acting as a solid wall
for SPH particles through `field_geom::MeshSdf`, with no boundary particles.

**Evidence tier:** verification (analytic closed forms, analytic-SDF parity,
global momentum balance, MPI decomposition invariance). No experimental
validation is claimed.

## Contact law

For a free particle at signed distance `φ` (positive in the fluid) from a body
translating at `u_w`, with outward normal `n`, inside the range `φ < r₀`:

```text
a = max(0, k (r₀ − φ) − γ (v − u_w)·n) · n
```

`k` (1/s²), `γ` (1/s) and `r₀` (m) are inputs per body. Elastic (`γ = 0`)
closed forms: max penetration below `r₀` is `v₀/√k`, contact time `π/√k`,
exit velocity `+v₀`. Damped rest height under gravity: `φ = r₀ − g/k`. The
reaction `−m a` is accumulated on the body.

Configure with:

```toml
[[sdf_wall.bodies]]
name = "floor"
shape = "stl"            # or "sphere" (center, radius) / "box" (min, max)
stl = "geometry/floor.stl"
scale = 1.0              # optional, applied before translate
translate = [0.0, 0.0, 0.0]
sign_method = "pseudonormal"   # default; needs a watertight STL. "winding_number" for open meshes
stiffness = 1.0e6
damping = 1000.0
cutoff = 0.0025
velocity = [0.0, 0.0, 0.0]     # optional constant translation
```

## Gates

### 1. Unit parity gates (`cargo test --release -p soil_sph_sdf_wall`)

Every STL is written with `field_geom::to_binary_stl`, saved to disk and
reloaded through `load_stl_sdf`, so the full STL → MeshSdf → force path is
exercised.

| Test | Reference | Band |
|---|---|---|
| STL plane vs analytic half-space | `φ = z`, `n = ẑ` | `< 1e-12` |
| Elastic bounce on STL plane | `v₀/√k`, `π/√k`, exit `+v₀`; and the analytic `Box3` trajectory | `1e-3`, `2e-3`, `1e-6`; STL = analytic to `1e-12` |
| Damped rest on STL plane | `r₀ − g/k` | `1e-9` relative |
| Translating STL plane (piston) | Galilean: exit `2u` | `1e-6` |
| STL icosphere vs analytic sphere SDF, sub 2–5 | sagitta bound `s = R − min_f dist(c, facet)` | `|Δφ| ≤ s` (rigorous); distance ratio > 3 and normal ratio > 1.6 per subdivision |
| Elastic bounce off STL icosphere vs analytic sphere, sub 3–5 | analytic `Sphere` exit velocity | `|Δv|/v₀ ≤ 2 ε_n`, monotone decrease |
| Open STL | rejected for pseudonormal sign, accepted for winding number | — |

Measured (R = 0.05 m, shell `φ ∈ [−r₀/2, r₀]`, r₀ = 4 mm):

| sub | facets | max `|Δφ|` (m) | sagitta bound (m) | max `ε_n` (rad) | bounce `|Δv|/v₀` |
|---:|---:|---:|---:|---:|---:|
| 2 | 320 | 8.873e-4 | 8.877e-4 | 1.710e-1 | — |
| 3 | 1280 | 2.261e-4 | 2.264e-4 | 8.632e-2 | 1.584e-1 |
| 4 | 5120 | 5.659e-5 | 5.689e-5 | 4.500e-2 | 6.344e-2 |
| 5 | 20480 | 1.412e-5 | 1.424e-5 | 2.203e-2 | 1.583e-2 |

Distance error is second order (×4 per subdivision) and sits just under the
rigorous sagitta bound; the normal error is first order (×2). Regenerate with
`uv run --with matplotlib python examples/sdf_wall_verify/sweep.py`
(`plots/sphere_parity_convergence.{csv,png}`).

![sphere parity convergence](plots/sphere_parity_convergence.png)

### 2. In-app gates at 1/2/4 MPI ranks (`mpi_invariance.py`)

`sdf_wall_verify --write-stl <dir>` writes `floor.stl` (12 facets) and
`sphere_s4.stl` (5120 facets). Four cases run at `1x1x1`, `2x1x1`, `4x1x1`:

| Case | Setup | Band |
|---|---|---|
| `plane_bounce` | 256 isolated particles (`2h = 0.6Δ`, no SPH pair forces) at 0.5 m/s onto the STL floor lifted by `translate` | penetration vs `v₀/√k` < 5e-3 rel; every exit `v_z = +v₀` to 1e-6 |
| `sphere_stl` / `sphere_analytic` | 64 isolated particles onto the 5120-facet STL sphere / analytic sphere | KE conserved to 1e-4; STL-vs-analytic momentum `|ΔP|/(M v₀) ≤ 2 ε_n = 0.090` |
| `fluid_rest` | 1280-particle WCSPH water column (Δ = 5 mm, H = 50 mm) held only by the STL floor (k = 1e6, γ = 1e3, r₀ = Δ/2) | time-averaged wall reaction over t ∈ [0.2, 0.4] s equals the weight to 1%; no particle reaches `φ ≤ 0` |

Every metric must also match the 1-rank run to `1e-9` relative. Results:
[`plots/sdf_wall_mpi_invariance.csv`](plots/sdf_wall_mpi_invariance.csv) and
[`../VERIFICATION.md`](../VERIFICATION.md) §5.

## Honest weaknesses

- **Contact is a penalty spring, not a pressure boundary condition.** Near an
  SDF wall the SPH kernel is truncated (no Adami dummy particles), so the
  near-wall pressure field is not consistent; only the integral (reaction =
  weight) is gated here. Particles in the `fluid_rest` column sit up to
  `r₀ − min φ` inside the cutoff.
- **Late-time lattice relaxation on a frictionless SDF floor.** In a 20 000-step
  (0.8 s) diagnostic run of `fluid_rest`, kinetic energy fell to ~4e-11 J by
  step 8000, then grew and saturated near 8e-5 J (≈ 3 cm/s RMS) by step 16 000
  while the neighbour count rose 138 240 → 142 406: the initial cubic lattice
  rearranges into a denser packing because a normal-only wall gives the bottom
  row no lateral registry. The identical column on three layers of frozen
  boundary particles stays below 4e-9 J. The gated window (steps 5000–10 000)
  contains the onset; the reaction-equals-weight check is a momentum balance and
  is unaffected, but this gate does **not** certify quiescent long-time rest.
- No tangential friction, no rotating / 6-DOF bodies, no Adami-style pressure
  extrapolation onto SDF walls.
- STL-vs-analytic sphere parity is bounded by facet resolution (first-order
  normal error); the band `2 ε_n` is an engineering bound from the measured
  normal error, not a proof.
- Ballistic cases use isolated particles, so they verify the wall law and
  STL path in the full app, not wall/SPH coupling (only `fluid_rest` does that).
