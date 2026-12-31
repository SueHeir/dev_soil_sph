# dev_soil_sph Numerical and Parallel Verification

This document records evidence that `dev_soil_sph` is numerically stable,
reproducible, and parallel-correct across MPI domain decompositions. These
checks are important release gates, but they are not independent evidence that
the granular-SPH physics reproduces an experiment, theory, or another solver.

Scientific validation and cross-code comparisons live in
[`VALIDATION.md`](VALIDATION.md).

---

## Summary Ledger

| Check | Example / Driver | Verification target | Pass band | Measured | Verdict |
|---|---|---|---|---|---|
| Uniform lattice rest state | [`rest_state`](rest_state/README.md) (`examples/rest_state/sweep.py`) | Zero-gravity periodic lattice preserves equilibrium | max speed `< 1e-2 m/s` (target `→ 0`) | `4.735e-15 m/s` | **PASS** |
| Column collapse MPI invariance | [`column_collapse/mpi_invariance.py`](column_collapse/mpi_invariance.py) | 1/2/4-rank `1x1x1`, `2x1x1`, `4x1x1` comparison on `config_a.toml` (`--features mpi_backend`) | every field at step 4000 within `1e-12`; final `profile_Linf ≤ 1e-6 m`, metric diffs `≤ 1e-6`, `max_t` rel diff `≤ 1e-4`; maximum speed reported only | step 4000 within `1.2e-24`; final values equal (`runout_n = 2.30`, `height_n = 1.07`) | **PASS** |
| Constitutive ODE convergence | `cargo test --release -p soil_sph_constitutive` | Dunatunga & Kamrin (2015) App. B single-point return map vs. 4th-order RK4 reference | 1st-order convergence in `Δt`, separation `ρ < ρ_c → σ = 0`, elastic & steady-shear limits; rigid rotation against `R s Rᵀ`; transport coefficients against Chapman–Enskog and Enskog | 25/25 `soil_sph_constitutive` unit tests pass | **PASS** |
| Narrow sub-domains | `cargo test -p soil_sph_core --features mpi_backend --test mpi_narrow_ranks` | 2 and 4 ranks equal 1 rank when a slab is narrower than the ghost cutoff | neighbour counts equal, fields within `1e-12` of the field maximum | 0 of 288 particles differ after 1 and 200 steps | **PASS** |
| Resting, flowing and rank-crossing beds | `cargo test -p soil_sph_core --features mpi_backend --test mpi_floor_ranks` | 2 and 4 ranks equal 1 rank on a flat bed, at slope 0.40, at slope 0.30 with `wall_friction = 0.25`, and launched at 1 m/s so that 32 and 64 parcels change rank | every field within `1e-9` of its largest value after 300 steps | largest difference `2.3e-26`; losing a parcel's stored stress on a rank change gives `5.8e-4` | **PASS** |
| Complete lattices | `cargo test -p soil_sph_core --features mpi_backend --test mpi_lattice_layers` | blocks a whole number of spacings long, placed off the origin, get every layer on 1, 2 and 4 ranks | no empty lattice cell, equal parcel lists | 640 of 640 parcels on 1, 2 and 4 ranks; 480 when the count is rounded down | **PASS** |
| Free-surface profile plugin MPI invariance | [`free_surface_profile/mpi_invariance.py`](free_surface_profile/README.md) | 1/2/4-rank `1x1x1`, `2x1x1`, `4x1x1` invariance of every recorded history row, snapshot profile, final profile and derived toe / `A_n` / arrest time (`--features mpi_backend`) | `t = 0` bit-identical; `t > 0` lengths `≤ 1e-6 m`, speed / KE rel `≤ 1e-4` | 254/254 `t > 0` values bit-identical on 2 and 4 ranks; KE rel `1.2e-15` | **PASS** |

---

## 1. Uniform Periodic Lattice Rest State (`rest_state`)

[`rest_state`](rest_state/README.md) (`examples/rest_state/config.toml`) places
a uniform periodic lattice of SPH particles at rest with zero gravity and checks
that the kernel gradient sum, continuity update, constitutive evaluation, and
momentum gather introduce no spurious acceleration.

| Check | Criterion | Measured |
|---|---|---|
| Rest state (no gravity, periodic lattice) | max speed `→ 0` (`< 1e-2 m/s`) | `4.735e-15 m/s` |

Regenerate with `python3 examples/rest_state/sweep.py` (which pairs `rest_state`
with `hydrostatic_column` to emit the combined figure below):

![rest-state and hydrostatic validation](rest_state/plots/rest_hydrostatic_validation.png)

**Honest weakness:** This checks zero-gravity static equilibrium on a regular
periodic lattice; it does not test free-surface dynamics, boundary
extrapolation, or large plastic shear.

---

## 2. MPI 1/2/4-Rank Domain-Decomposition Invariance (`column_collapse`)

[`column_collapse/mpi_invariance.py`](column_collapse/mpi_invariance.py) builds
`column_collapse` with `--features mpi_backend` and runs `config_a.toml` across
`1x1x1`, `2x1x1`, and `4x1x1` x-decompositions (`mpirun -np {1,2,4}`).

Tolerances:
- every particle field at step 4000: difference `≤ 1e-12` of the largest value in its group
- final `profile_Linf ≤ 1.0e-6 m`
- final scalar metrics (`front_reach`, `h_max`, `runout_n`, `height_n`) abs diff `≤ 1.0e-6`
- final `max_t` rel diff `≤ 1.0e-4` (or `1e-12` abs)
- final `max_speed`: reported, not gated

| Ranks | Layout | `n_fluid` | run-out | height | `front_reach` (m) | `h_max` (m) | `profile_Linf` vs 1-rank | Result |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| 1 | `1x1x1` | 300 | `2.30` | `1.07` | `0.080300` | `0.026800` | `0.000e+00 m` | reference |
| 2 | `2x1x1` | 300 | `2.30` | `1.07` | `0.080300` | `0.026800` | `0.000e+00 m` | **PASS** |
| 4 | `4x1x1` | 300 | `2.30` | `1.07` | `0.080300` | `0.026800` | `0.000e+00 m` | **PASS** |

Measured 2026-12-26 on `x86_64` Linux. **PASS.** The gate always runs all three layouts and compares ranks only; whether
the deposit matches the experiments is judged by `sweep.py` (`config_a` misses that band).

- Step 4000: every particle field agrees within `1.2e-24` of the largest value in its group
  (limit `1e-12`).
- End: run-out `2.30`, height `1.07`, `front_reach = 0.080300 m`, `h_max = 0.026800 m`, the
  profile (`0.000e+00 m`) and `max_t = 4.759e-6 m²/s²` agree.
- Final maximum speed: `4.567e-2 m/s` on all three. It is reported but not gated, because
  round-off grows exponentially in the collapse: one rank with a velocity changed by
  `1e-34 m/s` drifts from itself as fast as two ranks do.

Leaving out the halo exchange after the wall update makes the step-4000 state differ by
`0.49`, so the gate detects a real exchange error.

Until 2026-12-25 the gate limited the final maximum speed to `1e-4` (relative) and stopped if
`config_a` missed its run-out band. Results are recorded in
[`column_collapse/plots/column_collapse_mpi_invariance.csv`](column_collapse/plots/column_collapse_mpi_invariance.csv).

Differences between decompositions stay at round-off level at first by running
`sph_conduction` before `sph_integrate_density` (so local and ghost neighbors
read the same step-start `ρ^n`), invoking an explicit intra-step
`soil_core::forward_comm_borders` after the constitutive update, and using
allocation-free register Neumaier compensated summation across all four SPH
gather passes.

**Honest weakness:** This verifies 1D x-slab decomposition (`1x1x1`, `2x1x1`,
`4x1x1`) on the coarse `config_a` geometry (`n_fluid = 300`); it establishes
parallel correctness, not physical accuracy against experiment (which is tracked
in [`VALIDATION.md`](VALIDATION.md)).

---

## 3. Constitutive Unit & ODE Convergence Verification (`soil_sph_constitutive`)

The workspace unit test suite (`cargo test --release --workspace`) includes the
Dunatunga & Kamrin (2015) Appendix B single-point verification in
`crates/soil_sph_constitutive/src/tests.rs`: a single material point is driven with a
prescribed velocity-gradient history `L(t)` (simple shear → isotropic
compression → extension) and compared against an independent 4th-order
Runge–Kutta integration of the continuous constitutive ODE, verifying first-order
convergence in `Δt`, tension-free separation (`ρ < ρ_c → σ = 0`), elastic trial
preservation below yield, and steady-shear convergence to `μ(I)`.

Rigid rotation about four axes by up to 90° must reproduce `R s Rᵀ` at first order in
`Δt`. The code failed this until 2026-12-25 because the co-rotational term had the
wrong sign, which the RK4 comparison missed by calling the same function; the RK4 rate
now builds its own `W s − s W`. The kinetic-theory viscosity and conductivity must equal
the elastic Enskog values from `Φ = 10⁻³` to `0.6` and the expanded Gidaspow closure at
`e = 0.7`, both to `1e-12`. The code failed both until the same date.

---

## 4. Free-Surface Profile Plugin MPI Invariance (`free_surface_profile`)

[`free_surface_profile`](free_surface_profile/README.md) attaches
`soil_sph_core::free_surface::FreeSurfaceProfilePlugin` to a 300-particle
quasi-2-D slump and dumps every recorded quantity at full `f64` precision.
[`mpi_invariance.py`](free_surface_profile/mpi_invariance.py) runs it on
`1x1x1`, `2x1x1` and `4x1x1` and compares against 1 rank: 21 history rows
(time, contiguous front, front reach, centre and peak height, peak speed,
kinetic energy), 4 snapshot profiles (initial, two normalized-time and one
absolute-time request), the final profile, and the derived contiguous toe,
`A_n` and 95 % arrest time.

Measured 2026-12-26 on `x86_64` Linux:

| Ranks | History rows | Snapshots | `n_mobile` | `t = 0` bit-identical | `t > 0` values bit-identical | max length diff | KE rel diff | Result |
|---:|---:|---:|---:|---|---:|---:|---:|---|
| 1 | 21 | 4 | 300 | yes | 254/254 | `0` | `0` | **PASS** |
| 2 | 21 | 4 | 300 | yes | 254/254 | `0` | `9.1e-16` | **PASS** |
| 4 | 21 | 4 | 300 | yes | 254/254 | `0` | `1.2e-15` | **PASS** |

Derived on all three layouts: toe `0.04750 m`, `A_n = 0.7150`, `t_95 = 0.1000 s`
(`0.7181` before the granular wall update; `0.7369` was recorded earlier; the code before the stress fixes gives `0.7182`).
The only non-bit-identical quantity is the kinetic energy, a per-rank sum
whose summation order follows the decomposition; every max-reduced quantity is
exactly invariant. Pass band: `t = 0` bit-identical (KE rel `≤ 1e-13`),
`t > 0` lengths `≤ 1e-6 m` and speed / KE rel `≤ 1e-4` (the
`column_collapse` tolerances).

**Honest weakness:** This is a bookkeeping and reduction check of a
diagnostic, not a physics check; only `x`-slab decompositions are exercised,
and the bit-exact `t > 0` result relies on the solver's own decomposition
invariance (section 2).

---

## 5. STL / Signed-Distance-Field Solid Walls (`soil_sph_sdf_wall`, `sdf_wall_verify`)

**Evidence tier:** verification (closed-form contact solutions, analytic-SDF
parity, momentum balance, MPI decomposition invariance). No experimental
validation is claimed. Full description: [`sdf_wall_verify/README.md`](sdf_wall_verify/README.md).

An arbitrary closed STL surface is loaded through `field_geom::MeshSdf` and acts
as a solid wall for SPH particles via a normal penalty law
`a = max(0, k (r₀ − φ) − γ (v − u_w)·n) n`, with no boundary particles.

| Gate | Reference | Pass band | Measured (`macos-arm64-a` / `-macos-arm64-b`, `arm64`) | Verdict |
|---|---|---|---|---|
| Unit parity (`cargo test --release -p soil_sph_sdf_wall`, 9 tests) | `φ = z` half-space; `v₀/√k`, `π/√k`, exit `+v₀`; rest at `r₀ − g/k`; Galilean piston; icosphere vs analytic sphere sagitta bound | see README table | 9/9 pass (5 repeated runs); icosphere `|Δφ|` 8.873e-4 → 1.412e-5 m for sub 2 → 5, under sagitta bound each level | **PASS** |
| `plane_bounce` (256 particles, STL floor, 1/2/4 ranks) | `v₀/√k` penetration, exit `+v₀` | `< 5e-3`, `< 1e-6` rel | `1.042e-7`, `1.207e-7` | **PASS** |
| `sphere_stl` / `sphere_analytic` (64 particles, 5120-facet STL / analytic sphere) | KE conservation | `< 1e-4` rel | `1.463e-6` / `2.271e-6` (`x86_64` Linux; 49 particles before 2026-12-27) | **PASS** |
| STL vs analytic sphere momentum parity | analytic `Sphere` SDF | `|ΔP|/(M v₀) ≤ 2 ε_n = 0.090` | `7.649e-3` | **PASS** |
| `fluid_rest` (1280-particle WCSPH column on STL floor) | time-avg wall reaction = weight, `min φ > 0` | `|R/W − 1| < 0.01` | `0.99999`, `min φ = 2.350e-3 m` | **PASS** |
| 1/2/4-rank invariance (`sdf_wall_verify/mpi_invariance.py`, `--features mpi_backend`) | 1-rank run | rel diff `≤ 1e-9` on all metrics | `0.000e+00` (bit-exact) for all four cases | **PASS** |

Data: [`sdf_wall_verify/plots/sdf_wall_mpi_invariance.csv`](sdf_wall_verify/plots/sdf_wall_mpi_invariance.csv),
[`sdf_wall_verify/plots/sphere_parity_convergence.csv`](sdf_wall_verify/plots/sphere_parity_convergence.csv).

**Honest weakness:** contact is a normal penalty spring, not a pressure
boundary condition (no Adami extrapolation, truncated kernel at the wall), so
only the integral reaction is gated in `fluid_rest`; no friction or moving
6-DOF bodies; ballistic cases use isolated particles; the `fluid_rest` column
shows late-time lattice relaxation on the frictionless floor beyond the gated
window; decomposition is x-slab only.
