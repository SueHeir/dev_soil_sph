# `free_surface_profile` — MPI invariance of the free-surface profile plugin

Verification driver for `soil_sph_core::free_surface` (re-exported from the
prelude): the reusable free-surface height-profile and front-kinematics
diagnostic used by `bench_lube2005_granular_collapse` and `column_collapse`.

## What the plugin provides

| Symbol | Kind | Purpose |
|---|---|---|
| `ProfileGrid` | value | uniform bins over `x ∈ [-span, +span]`, floor + clamp binning |
| `accumulate_surface_profile` | pure, slice-in | per-bin max of `z + surface_offset` over mobile particles; front reach, peak speed, kinetic energy, peak `temperature`, count |
| `reduce_surface_sample` | MPI | max-reduce the profile and extrema, sum-reduce energy and count |
| `contiguous_toe` | pure | front distance walking outward from `x = 0`, stopping at two consecutive bins below `h_toe` |
| `outermost_toe` | pure | furthest bin with `h ≥ h_toe` (no contiguity requirement) |
| `normalized_profile_area` | pure | `∫h dx / (2 · toe · h_max)` |
| `arrest_time` | pure, SoA | first time the front reach covers `frac` of its final excursion |
| `FreeSurfaceProfilePlugin` / `FreeSurfaceProfiler` | plugin + resource | configured from the run `Config` at `PostSetup`; records a SoA front history every `sample_interval_steps` and one-shot profile snapshots at requested (optionally normalized) times; CSV writers |

The kernels take structure-of-arrays columns and do not allocate. The recorder
reserves its history and snapshot buffers at setup, so the per-step path does
not allocate while the reserved capacity holds. Steps with nothing due return
before touching the atom registry or communicating.

## Gates

* **Unit tests** (`cargo test -p soil_sph_core free_surface`): binning edges
  and clamping; floor binning equals the legacy truncating cast for every
  sampled `x`; boundary particles and ghosts (beyond `n`) excluded; per-part
  accumulation merged by max/sum is bit-identical to whole-set accumulation
  for 2, 4 and 7 parts (the in-process analogue of a rank split); contiguous
  vs outermost toe on a deposit with a detached straggler; `A_n = 1` for a
  rectangle and `1/2` for a triangle; arrest-time thresholds and edge cases;
  snapshot storage and CSV layout.
* **MPI 1/2/4-rank invariance** (`python3 examples/free_surface_profile/mpi_invariance.py`):
  a 300-particle quasi-2-D slump on a frozen floor, run as `1x1x1`, `2x1x1`,
  `4x1x1`, compared field-by-field against 1 rank at full `f64` precision
  (`raw.txt`): every history row, every snapshot profile, the final profile,
  and the derived toe / `A_n` / arrest time.
  * `t = 0` (identical lattice): history row and initial snapshot
    **bit-identical**; kinetic energy rel ≤ `1e-13`.
  * Row count, snapshot labels and mobile-particle count identical.
  * `t > 0`: lengths/heights abs ≤ `1e-6 m`, peak speed and kinetic energy
    rel ≤ `1e-4` (same tolerances as `column_collapse/mpi_invariance.py`).
  The maximum observed deviations, and how many recorded values are
  bit-identical, are written to `plots/free_surface_profile_mpi_invariance.csv`.

## Honest weakness

This verifies the diagnostic's binning, reductions and bookkeeping, not any
physics: the slump itself is only a source of particle motion. Only `x`-slab
decompositions are exercised; the profile is measured about `x = 0` with a
fixed grid (no moving origin, no `y` resolution).

## Refactor equivalence (affected benchmark gates)

`bench_lube2005_granular_collapse` and `column_collapse` were switched from
their private recorders to this plugin. Every config of both was run from
`origin/main` (`82407e9`) and from this branch on the same host (`macos-arm64-b`,
`aarch64-apple-darwin`), dumps disabled, output dirs redirected; exit code,
stdout, stderr and every output CSV were compared byte-for-byte (stdout after
normalizing the output-directory path printed by `column_collapse`).

| Gate | Cases | Exit codes | stdout / stderr | CSVs | Verdicts |
|---|---|---|---|---|---|
| `bench_lube2005_granular_collapse` | `a0p5 a1 a1p5 a2 a3 a5 a7 negctl` | identical | identical | `profile`, `front_history`, `transient_profiles` identical | 7 PASS, `a0p5` FAIL (unchanged, documented) |
| `column_collapse` | `config, a, b, c, negctl, sweep_a0p5, sweep_a1, sweep_a3, sweep_a6` | identical | identical | `profile` identical | 7 PASS, `config_b` and `sweep_a1` FAIL (unchanged) |
| Lube `a2` at 1/2/4 ranks (`macos-arm64-a`, `--features mpi_backend`) | `1x1x1 2x1x1 4x1x1` | identical | gate lines identical | all three CSVs identical before/after | PASS on every layout |
| `column_collapse/mpi_invariance.py` (`macos-arm64-a`) | 1/2/4 ranks | 0 / 0 | identical | summary CSV identical before/after | PASS, bit-exact |
