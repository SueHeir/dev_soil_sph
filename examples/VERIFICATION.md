# dev_soil_sph Numerical and Parallel Verification

This document records evidence that `dev_soil_sph` is numerically stable,
reproducible, and parallel-correct across MPI domain decompositions. These
checks are important release gates, but they are not independent evidence that
the granular-SPH physics reproduces an experiment, theory, or another solver.

Scientific validation and cross-code comparisons live in
[`VALIDATION.md`](VALIDATION.md).

---

## Summary Ledger

| Check | Example / Driver | Verification target | Pass band | Measured (`Elizabeths-Mac-Mini-2`, `arm64`) | Verdict |
|---|---|---|---|---|---|
| Uniform lattice rest state | [`rest_state`](rest_state/README.md) (`examples/rest_state/sweep.py`) | Zero-gravity periodic lattice preserves equilibrium | max speed `< 1e-2 m/s` (target `→ 0`) | `4.735e-15 m/s` | **PASS** |
| Column collapse MPI invariance | [`column_collapse/mpi_invariance.py`](column_collapse/mpi_invariance.py) | 1/2/4-rank `1x1x1`, `2x1x1`, `4x1x1` invariance on `config_a.toml` (`--features mpi_backend`) | `profile_Linf ≤ 1e-6 m`, metric diffs `≤ 1e-6`, speed/T rel diff `≤ 1e-4` | `0.000e+00` bit-exact across 1, 2, 4 ranks (`runout_n = 2.50`, `height_n = 0.99`) | **PASS** |
| Constitutive ODE convergence | `cargo test --release -p soil_sph_constitutive` | Dunatunga & Kamrin (2015) App. B single-point return map vs. 4th-order RK4 reference | 1st-order convergence in `Δt`, separation `ρ < ρ_c → σ = 0`, elastic & steady-shear limits | 33/33 workspace unit tests pass | **PASS** |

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
- `profile_Linf ≤ 1.0e-6 m`
- scalar metrics (`front_reach`, `h_max`, `runout_n`, `height_n`) abs diff `≤ 1.0e-6`
- `max_speed` rel diff `≤ 1.0e-4` (or `1e-9` abs)
- `max_t` rel diff `≤ 1.0e-4` (or `1e-12` abs)

| Ranks | Layout | `n_fluid` | run-out | height | `front_reach` (m) | `h_max` (m) | `profile_Linf` vs 1-rank | Result |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| 1 | `1x1x1` | 300 | `2.50` | `0.99` | `0.087800` | `0.024800` | `0.000e+00 m` | **PASS** |
| 2 | `2x1x1` | 300 | `2.50` | `0.99` | `0.087800` | `0.024800` | `0.000e+00 m` | **PASS** |
| 4 | `4x1x1` | 300 | `2.50` | `0.99` | `0.087800` | `0.024800` | `0.000e+00 m` | **PASS** |

All three rank counts also match identically in `max_speed = 8.126e-2 m/s` and
`max_t = 5.609e-6 m²/s²`. Results are recorded in
[`column_collapse/plots/column_collapse_mpi_invariance.csv`](column_collapse/plots/column_collapse_mpi_invariance.csv).

Bit-exact invariance across decompositions is achieved by running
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
