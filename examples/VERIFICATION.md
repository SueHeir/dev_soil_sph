# dev_soil_sph Numerical and Software Verification

This document records evidence that dev_soil_sph is numerically convergent,
reproducible, parallel-correct, and wired through its public APIs as intended.
These are release gates, not evidence that the granular-SPH *physics* reproduces
an experiment, a published result, or another solver.

Scientific validation and cross-code comparison live in
[`VALIDATION.md`](VALIDATION.md).

**Provenance convention.** Every "current result" below says whether it was
**run** (executed on 2026-11-28 in this worktree, exit code captured directly)
or **committed** (read out of a checked-in figure, CSV, or README). Exit codes
are the verdict: every example and every sweep driver exits non-zero on FAIL.

**Executed on 2026-11-28** after `source ~/projects/.build-env`:

Each command below was run through the local job queue (`qsub -q build`, job
`5893`) and its exit code read back from the job log, not inferred from output
text:

| Command | Exit code |
|---|---:|
| `cargo build --release --workspace --all-targets` | `0` |
| `cargo test --workspace` | `0` (32 tests, 0 failed) |
| `validation/run.sh` | `1` — **expected**; 4 passed, 1 failed (`column_collapse`, see [`VALIDATION.md`](VALIDATION.md#column_collapse--granular-column-run-out-and-deposit-height)) |
| `--example rest_state -- examples/rest_state/config.toml` | `0` |
| `--example hydrostatic_column -- examples/hydrostatic_column/config.toml` | `0` |
| `--example simple_shear_mu_i` | `0` |
| `--example footpad -- examples/footpad/config.toml` | `0` |
| `--example column_collapse -- examples/column_collapse/config_a.toml` | `0` |
| `--example column_collapse -- examples/column_collapse/config_negctl.toml` | `0` |
| `--example haff_cooling -- examples/haff_cooling/config.toml` | `0` |
| `--example shear_heating -- examples/shear_heating/config.toml` | `0` |
| `--example conduction_test -- examples/conduction_test/config.toml` | `0` |
| `--example defluidization -- examples/defluidization/config.toml` | `0` |

Inside `validation/run.sh`, `column_collapse/sweep.py` reported the three
failing cases by exit code — `FAIL: config_sweep_a0p5.toml exit=1; expected 0`,
and likewise for `config_sweep_a1` and `config_sweep_a6` — and printed PASS for
`config_a`, `config_b`, `config_c`, `config_sweep_a3`, and (by inversion)
`config_negctl`. `config_a` and `config_negctl` were additionally run on their
own, both exit `0`, as the table above records; `config_b`, `config_c`, and
`config_sweep_a3` were only run through the sweep driver.

**Read this first: what is missing.** Of the four things this document is
supposed to establish, two have no evidence at all. There is **no determinism or
restart gate** of any kind, and **no MPI verification whatsoever** — not one
multi-rank run has ever been done in this repo. Convergence evidence exists but
is element-level: there is **no timestep-convergence study of the SPH solver**,
and the only spatial ladder is three points at one aspect ratio. API-contract
coverage is the healthiest of the four and is still helper-level. The sections
below say so explicitly rather than listing only what exists.

---

## Numerical verification

### Constitutive time-integration convergence (the only convergence gate)

`crates/sph_constitutive/src/tests.rs::gate1_first_order_convergence_to_rk4`
is the repo's one real convergence study, and it is an element test, not a
solver test. It drives one material point through a prescribed
`L(t)` history — simple shear, then isotropic compression, then isotropic
extension across the `ρ_c` separation threshold — and compares the production
first-order return-map update against an **independently written 4th-order
Runge-Kutta integration of the same continuous ODE** at `dt = 1e-9 s`.

| Property | Value |
|---|---|
| Evidence tier | Numerical convergence against an independent integrator of the same law |
| Reference | Dunatunga & Kamrin (2015), *JFM* **779**:483, DOI [10.1017/jfm.2015.383](https://doi.org/10.1017/jfm.2015.383), App. B verification protocol; `docs/physics-design.md` §8 item 1 |
| Pass band | error strictly decreasing over `dt ∈ {4e-7, 2e-7, 1e-7, 0.5e-7}`; mean observed order `∈ (0.7, 1.4)`; final relative error `< 1e-2` |
| Current result | **PASS** — run, `cargo test --workspace` exit `0` |
| Where it is weak | The RK4 reference integrates the *same* ODE the scheme discretizes, so this proves the discretization converges to its own continuum limit — not that the continuum limit is the right constitutive law. It also fixes one `L(t)` history and one material; no order is established for the SPH spatial operators, which are what the solver's accuracy actually hinges on. |

### SPH kernel verification

`crates/sph_kernel/src/lib.rs` carries ten tests on the Wendland C2 kernel in
2-D and 3-D. All ten were **run** (`cargo test --workspace`, exit `0`).

| Check | Pass band | Current result |
|---|---|---|
| `normalization_3d` — `∫ W 4πr² dr` by midpoint quadrature | `|I − 1| < 1e-3` | PASS (run) |
| `normalization_2d` — `∫ W 2πr dr` | `|I − 1| < 1e-3` | PASS (run) |
| `compact_support` — `W = ∇W = 0` for `r ≥ 2h`, `support_radius = 2h` | exact zero | PASS (run) |
| `positive_and_monotonic` — `W > 0`, non-increasing on `[0, 2h)` | `W(r) ≤ W(r−Δ) + 1e-15` | PASS (run) |
| `gradient_sign_points_inward` — `∇W ∥ −dx`, `dW/dr < 0` | sign only | PASS (run) |
| `gradient_magnitude_matches_finite_difference` — 29 radii | `||∇W| − |dW/dr|_FD| < 1e-4` | PASS (run) |
| `symmetry` — `W` radial, `∇W` odd, direction-independent magnitude | `1e-15` | PASS (run) |
| `partition_of_unity_lattice_3d` — `Σ_j V_j W_ij` at `Δ/h = 0.5` | `|Σ − 1| < 5e-3` | PASS (run) |
| `partition_of_unity_lattice_2d` — same, 2-D | `|Σ − 1| < 5e-3` | PASS (run) |
| `w_zero_matches_w_at_origin` | `1e-15` | PASS (run) |

**Where this is weak.** Every one of these is a closed-form property of the
Wendland C2 function verified against itself or against quadrature — correct,
cheap, and completely blind to the solver's actual error source. Partition of
unity is asserted only on a **perfect cubic lattice** at one resolution
(`Δ/h = 0.5`). The SPH consistency error that matters is the one on the
*disordered, free-surface-truncated* particle distributions the examples
actually run on, and nothing here measures it. The documented degradation the
test comment itself records — 3.4 % error at `Δ/h = 1` versus 0.06 % at
`Δ/h = 0.5` — is not gated at any other resolution.

### SPH operator consistency (`conduction_test`)

The one check of an assembled SPH *field* operator rather than the bare kernel.
`conduction_test` imposes `T(x) = T₀(1 + A sin(2πx/L_x))` on a 720-particle
block, runs one step, and takes the least-squares slope of the gathered
conduction term `lap_t` against `(T − T₀)`, which for small `A` (so `κ ≈ const`)
must equal `−κ(T₀)k²`.

| Property | Value |
|---|---|
| Evidence tier | Numerical operator consistency against the closed form of the continuum operator |
| Reference | `∇·(κ∇T) = κ∇²T = −κk²(T − T₀)` for a single Fourier mode |
| Pass band | relative error `< 0.20` |
| Current result | **PASS** — **run** 2026-11-28, exit `0`: measured slope `−3.8348e3` against analytical `−3.9997e3`, relative error `0.041`, at `κ(T₀) = 2.5328e-1 Pa·s` and `k = 125.7 1/m` |
| Where it is weak | A **20 % band on a second-order discretization check is very loose** — a 4.1 % error passes, but so would a nearly 5× worse operator. It is measured at one wavenumber, one resolution, and one amplitude, so no order of convergence is established: the right test refines `Δ/h` and `k` and fits the observed order. `κ` is taken from the code's own kinetic-theory conductivity on both sides, so this verifies the Laplacian assembly, not the transport coefficient (see [`VALIDATION.md`](VALIDATION.md#missing-validation) item 2). `validation/manifest.toml` classifies the example as a demo for exactly this reason. |

### Spatial-resolution convergence (`column_collapse` a/b/c)

`examples/column_collapse/config_{a,b,c}.toml` are the same `a = 2` column at
three particle spacings. This is the only resolution ladder in the repo.

| Config | Spacing | Particles | Run-out `(L∞−L0)/L0` | Height `H∞/L0` |
|---|---|---:|---:|---:|
| `a` | 5.0 mm | 300 | 2.50 | 1.49 |
| `b` | 3.3 mm | 900 | 2.50 | 1.32 |
| `c` | 2.5 mm | 2400 | 2.50 | 1.32 |

| Property | Value |
|---|---|
| Evidence tier | Self-convergence (three points, no Richardson extrapolation) |
| Reference | none — this is convergence toward dev_soil_sph's own fine-resolution answer |
| Pass band | run-out consistent across a/b/c, asserted inside the same Lube/Lajeunesse `[2.40, 3.60]` band |
| Current result | **PASS** — committed (`validation/README.md`, `examples/column_collapse/README.md`); the figures were regenerated by the `validation/run.sh` executed on 2026-11-28 |
| Where it is weak | Run-out is quantized to `0.05 L0` by the deposit-profile binning, so "2.50 at all three spacings" is partly a reporting artifact, not demonstrated grid independence; the height observable is *not* converged (`1.49 → 1.32 → 1.32`, a 11 % move between the two coarsest); three points over a 2× spacing range cannot establish an order of convergence; and the ladder exists only at `a = 2`, the one aspect ratio that passes its experimental band. |

### Timestep convergence of the SPH solver — **MISSING**

No example sweeps `dt`. Every SPH example runs at the single `dt` written in
its `config.toml`. The nearest thing is a prose claim in
[`simple_shear_mu_i/README.md`](simple_shear_mu_i/README.md) — "a 10× finer
step leaves μ unchanged to 6 s.f." — which is an element-level statement about
the return map in isolation, is not asserted by any gate, and says nothing
about the coupled density/velocity-gradient/momentum passes. DIRT's
`examples/bench_convergence` is the pattern to copy. Tracked below as a
FOLLOWUP.

### Boundedness and arrest guards

These are stability guards, not accuracy checks. They exist so that "matches
the reference" cannot be reached through a blow-up, and they are the reason a
diverging run fails loudly instead of printing a number.

| Example | Guard | Pass band | Current result |
|---|---|---|---|
| `rest_state` | lattice must not drift | max speed `< 1e-2 m/s` | **PASS**, `1.422e-15 m/s` — run, exit `0` |
| `hydrostatic_column` | column must settle | max fluid speed `< 0.5 m/s` (sound speed is 50 m/s) | **PASS**, `4.637e-4 m/s` — run, exit `0` |
| `hydrostatic_column` | density field must stay tight | spread `(ρ_max−ρ_min)/ρ < 2 %` | **PASS**, `0.016 %` — run, exit `0` |
| `column_collapse` | deposit must arrest and stay bounded | max speed `< 1 m/s`, granular `T < 1` | **PASS** for every case — committed |
| `defluidization` | transient must stay bounded | max speed `< 2 m/s` | **PASS**, `1.763e-3 m/s` — run, exit `0` |

**Where this is weak.** Each threshold is an order-of-magnitude sanity bound
chosen against the 50 m/s numerical sound speed, not a derived stability limit.
There is no CFL/Courant audit and no check that the configured `dt` actually
satisfies the acoustic and viscous stability conditions in
`docs/physics-design.md` §6 — the configs assert it by construction.

### Gate falsifiability (negative controls)

A pass band that can never reject is not a gate. Two controls exist, and both
are genuine verification of the *harness* rather than of the physics.

| Control | Mechanism | Pass band | Current result |
|---|---|---|---|
| `column_collapse/config_negctl.toml` | identical geometry/resolution to config `a`, over-frictional material (`μ_s = 2.0, μ_2 = 2.5`, friction angle ≈ 63–68°); `[validation] expect = "reject"` inverts the verdict | the **same** `[2.40, 3.60]` / `[0.80, 1.70]` `a = 2` band must reject it | **PASS by rejection** — **run** 2026-11-28, exit `0`: run-out `−0.10`, height `1.90`, both outside the band |
| vacuity guard on the same control | the *real* material declared `expect = "reject"` must FAIL | `rc = 1` with "wrong physics landed INSIDE the band … the gate is vacuous" | **PASS** — committed (`validation/README.md`); **not re-executed** on 2026-11-28, because it requires editing a config |
| `footpad/config_negctl.toml` | same plate and bed, gravity disabled | must be rejected by the same Bekker/DIRT exponent oracle | **REJECTED** as required — run via `footpad/sweep.py`, exit `0` |

**Where this is weak.** The negative controls are *far* outside the band on
both axes — an unambiguous rejection, which also means they do not probe the
band edge. Neither control establishes the gate's sensitivity: there is no
"marginally wrong" material that lands just outside, so we do not know how
wrong a model has to be before these gates notice. The other two validations
(`hydrostatic_rest`, `mu_i_return_map`) have **no** negative control at all.

---

## Reproducibility and restart verification

### **MISSING in full.**

There is no determinism gate, no restart/checkpoint gate, and no byte-level
digest comparison anywhere in the repo — contrast DIRT's
`bench_restart_determinism`, `bench_clump_insertion_determinism`, and
`bench_clump_inertia_sampler`.

What can be said honestly:

- **One observed, unasserted reproducibility result.** The full set was re-run
  on 2026-11-28 (`validation/run.sh`, plus every example and demo individually)
  and **every committed figure and CSV regenerated byte-identically** — after
  the run, `git status --porcelain` listed only the three documents this change
  edits and nothing under `examples/*/plots/` or `examples/*/data/`. That covers
  `column_collapse_results.csv`, `footpad/data/validation_summary.csv`, both
  `footpad/data/*/sinkage.csv` traces, and all five committed plots. It is real
  evidence that the solver, the sweep drivers, and the plotting are deterministic
  on one host; it is **not** a gate, nothing asserts it, a different host or
  matplotlib version would likely break the image comparison, and it says nothing
  about cross-platform or cross-rank reproducibility.
- **Insertion is deterministic by construction, not by test.** Particles are
  placed on a cell-centred lattice by `sph_atom::insert` (verified for
  geometry, not repeatability, by `lattice_axis_cell_centered` and
  `lattice_axis_thin_slab_single_layer`; both **run**, exit `0`). There is no
  random non-overlap inserter, so dev_soil_sph does not have the
  under-insertion failure that invalidated DIRT's `bench_column_collapse`.
  Nothing asserts that two runs of the same config agree, byte-wise or at all.
- **Nothing compares a run against the committed numbers.** The byte-identical
  result above was *observed* by running `git status`, not asserted: the
  `sweep.py` drivers overwrite `plots/*` and `data/*` from a fresh run, and no
  gate checks the new values against the stored ones. A regression that stayed
  inside a pass band would be silently re-plotted. The ratchet floor in
  `hydrostatic_column` (`dp/dz` ratio `≥ 0.8208`) is the only regression lock
  of any kind in the repo, and it guards one scalar.
- **One run of `defluidization` writes `dump/*.lammpstrj`** for OVITO, which is
  `.gitignore`d; no trajectory is committed for comparison.

---

## MPI and parallel correctness

### **MISSING in full — and this is the largest verification gap.**

dev_soil_sph has **zero** multi-rank runs, in CI or on disk. Verified on
2026-11-28:

- Every crate takes `soil_core` with `default-features = false`
  (`crates/sph_atom/Cargo.toml:9`, `crates/sph_physics/Cargo.toml:9`,
  `crates/sph_core/Cargo.toml:9`), so soil's `mpi_backend` feature is off and
  the build uses `SingleProcessComm`.
- `Cargo.lock` contains `grass_mpi` (pulled in transitively by `grass_app`)
  but **no `mpi` or `mpi-sys` crate**, confirming no real MPI bindings are
  linked in any configuration this repo builds.
- No example config requests a decomposition: a grep for
  `decompos|nprocs|ranks|proc_grid` across every `examples/*/*.toml` returns
  nothing, and each `[domain]` block carries only box bounds.

This matters more here than it would for a DEM tier, because the one
genuinely SPH-specific parallel construct in the stack is unexercised: the
per-step pipeline in `crates/sph_physics/src/lib.rs` performs a **mid-step
`forward_comm_borders` halo exchange** between the density/velocity-gradient
pass and the momentum pass, to push fresh `ρ`, `p`, and `σ` to ghosts. That
exchange is the single real divergence from DEM's communication pattern
(`docs/architecture.md` §4), it is the piece most likely to be wrong under a
decomposition, and nothing in this repo has ever run it with more than one
rank. DIRT's `examples/bench_mpi_decomposition`
is the protocol to copy: the same seeded run at `1×1×1`, `2×1×1`, `2×2×1`,
asserted against the single-rank trajectory for particle identity, count,
momentum, energy, positions, and velocities. Tracked as a FOLLOWUP.

The gather formulation does at least make the *intent* checkable: both SPH
passes sum over a full neighbour list and write only the owner, so no reverse
communication is needed. That contract is asserted at runtime (next section)
but never exercised across a rank boundary.

---

## API and integration contracts

### Gather-formulation contract

`sph_density_velgrad` and `sph_momentum` both assert `!neighbor.newton` at
runtime with the message "dev_soil_sph uses a gather formulation; set
`[neighbor] newton = false`" (`crates/sph_physics/src/lib.rs:76`). Evidence
tier: runtime precondition. Pass band: panic on violation. Current result:
every example runs, so the assert holds for all committed configs (**run**,
all example exit codes `0` except the physics FAIL in `column_collapse`).
**Weak:** no test asserts the panic fires on a `newton = true` config, so the
guard itself is untested — contrast DIRT's `typed_schedule_validation`, which
checks the missing-provider failure path explicitly.

### Stress-reconstruction and tensor-algebra contracts

`crates/sph_physics/src/lib.rs` tests, both **run**, exit `0`:

| Test | Contract | Pass band | Result |
|---|---|---|---|
| `sym3_mat_vec_matches_dense` | `Sym3·v` equals the dense 3×3 product | exact/round-off | PASS (run) |
| `sigma_reconstructs_minus_p_i_plus_s` | `σ = −p I + s` from stored `pressure` and `dev_stress` | exact/round-off | PASS (run) |

**Weak:** these check two helper functions, not the pipeline that calls them.
There is no end-to-end contract test for the `SphDefaultPlugins` seam, no
schedule-ordering contract (does the constitutive update really run between the
two neighbour passes?), and no test that the mid-step `forward_comm_borders`
actually publishes the fresh stress to ghosts.

### Separation / EOS contracts

`crates/sph_constitutive/src/tests.rs`, both **run**, exit `0`:

| Test | Contract | Pass band | Result |
|---|---|---|---|
| `separation_below_rho_c_is_stress_free` | `ρ < ρ_c` wipes pressure, deviator, and full stress to exactly zero and sets `disconnected` | exact `0.0` | PASS (run) |
| `pressure_eos_and_separation_threshold` | `p(ρ_c) = 0`, `p(1.01 ρ_c) = 0.01 K`, and the documented sound speed | `1e-6` Pa on `p`; `|c − 50 m/s| < 1e-9` | PASS (run) |
| `elastic_step_below_yield_equals_trial` | below `μ_s p` the update returns the independently computed hypoelastic trial with `γ̇ᵖ = 0` | `1e-20` on the deviator, `1e-9` Pa on `σ_xx` | PASS (run) |
| `plastic_caps_stress_at_yield_surface` | the return map never leaves `τ̄ > μ(I) p` | see test | PASS (run) |
| `jaumann_term_is_traceless_and_symmetric_consistent` | objective rate stays traceless/symmetric | see test | PASS (run) |
| `kt_pressure_zero_at_zero_temperature` | `p_KT(T = 0) = 0` | exact | PASS (run) |
| `two_branch_reduces_to_contact_at_zero_temperature` | `σ(T = 0) = σ_contact` | see test | PASS (run) |
| `two_branch_adds_kt_pressure_and_viscous_stress` | `τ_KT,xy = 2 η_KT D'_xy` | `1e-6` relative | PASS (run) |
| `kt_shear_viscosity_scales_with_sqrt_t` | `η_KT ∝ √T`, zero at `T = 0` | `1e-9` on the 4×→2× ratio | PASS (run) |
| `kt_conductivity_scales_with_sqrt_t_and_is_positive` | `κ ∝ √T`, positive, zero at `T = 0` | `1e-9` on the ratio | PASS (run) |

**Weak:** these are tight, but every one is a property of the closure formula
checked against the same formula's algebra. They pin the implementation against
accidental change; they are not evidence that the closure is the right one.
The `√T` scaling tests in particular pass for *any* coefficient, because only
the exponent is asserted.

### Configuration and material-table contracts

`crates/sph_atom/src/lib.rs` tests, **run**, exit `0`:
`empty_column_is_empty` (fresh `SphAtom` has no rows),
`material_config_to_params_derives_shear` (`[material]` TOML → `MaterialParams`
with the derived shear modulus), `material_table_index_lookup` (per-type
material indexing). `crates/sph_atom/src/insert.rs`:
`lattice_axis_cell_centered`, `lattice_axis_thin_slab_single_layer`
(lattice-axis placement, including the single-layer slab case).

**Weak:** no negative config test anywhere — nothing checks that a malformed
or missing `[material]`/`[sph.insert]` block produces a clear typed error
rather than a panic or a silently wrong default. Contrast grass's
`fallible_config_matrix`. Insertion also writes core and `SphAtom` rows by
hand rather than going through soil's `ParticleStore`, which soil's own
documentation tells tiers not to do; no test guards that the two row sets stay
in step. Tracked as a FOLLOWUP.

### Continuous-integration gate

[`.github/workflows/ci.yml`](../.github/workflows/ci.yml) checks out `grass`
and `soil` siblings, then runs `cargo build --workspace --all-targets`,
`cargo test --workspace`, and `validation/run.sh`.

| Property | Value |
|---|---|
| Evidence tier | Build/test/validation gate |
| Pass band | all three steps exit `0` |
| Current result | **FAIL on `main`** — the five most recent CI runs are all red (three pushes to `main`, two pull-request runs; `gh run list --limit 5`). Run `42452949295` (2026-11-08, `main`): *Build workspace* ✓, *Test workspace* ✓, ***Run validation script* ✗** (verified via `gh run view`). Reproduced locally on 2026-11-28: build exit `0`, test exit `0`, `validation/run.sh` exit `1`. |
| Where it is weak | The red is **truthful, not broken**: `validation/run.sh` exits non-zero because `column_collapse` genuinely misses its cited experimental band at `a = 0.5, 1, 6`. But because the whole validation set is one step, CI cannot distinguish "the known physics FAIL" from "a new regression anywhere else", so it currently carries no regression signal at all. The workflow also pins nothing: `grass` and `soil` are checked out at branch tip while `Cargo.lock` pins `grass b804e720` / `soil 107fe7a3`, so a substrate change can turn CI red for reasons unrelated to this repo. Tracked as a FOLLOWUP. |

---

## Verification follow-ups

These are emitted as FOLLOWUP lines in [`VALIDATION.md`](VALIDATION.md#missing-validation)
so the planner can turn them into goals. In rank order of what a reviewer would
ask for first: MPI decomposition invariance, solver-level timestep convergence,
a determinism/restart gate, and splitting the CI validation step so a known
physics FAIL does not mask a regression.
