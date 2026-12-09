# Column Collapse

This example runs the granular column-collapse validation as an aspect-ratio
sweep against Lube/Lajeunesse experiments and the Lagree-Staron-Popinet (2011)
Eqs. 3.1-3.2 scaling bands.

Run the skeptic-facing column cases:

```bash
source ~/projects/.build-env
cargo run --release --example column_collapse -- examples/column_collapse/config_sweep_a0p5.toml
cargo run --release --example column_collapse -- examples/column_collapse/config_sweep_a1.toml
cargo run --release --example column_collapse -- examples/column_collapse/config_a.toml
cargo run --release --example column_collapse -- examples/column_collapse/config_sweep_a3.toml
cargo run --release --example column_collapse -- examples/column_collapse/config_sweep_a6.toml
cargo run --release --example column_collapse -- examples/column_collapse/config_negctl.toml
```

Regenerate the checked-in graph from the profiles emitted by those runs:

```bash
$BENCH_PYTHON examples/column_collapse/plot_results.py
```

![column-collapse aspect sweep vs reference bands](plots/column_collapse_reference_bands.png)

The figure shows the actual checks: normalized run-out and final height measured
from the emitted deposit profiles versus the Lube/Lajeunesse/LSP pass bands.
The `a=2` gate keeps the original bands unchanged: run-out `[2.40, 3.60]` and
height `[0.80, 1.70]`.

Current sweep result: `sweep.py` re-run 2026-12-09 from unchanged `main` on
`mini-1` (`Elizabeths-Mac-Mini`, `arm64`, Darwin), with interior-only Marrone
δ-SPH `DELTA_SPH = 0.05` gated by explicit `grad_rho_valid` for
`det(B_i) > 0.75`, `AV = (0.08, 0.60)`, and unrenormalized `velgrad`. **The
sweep exits non-zero (FAIL).** 5/6 plotted cases PASS (`a=0.5`, `a=2`, `a=3`,
`a=6`, `a=2 negctl`) and 1/6 honestly FAILS (`a=1` height `0.69 < 0.75`). The
`a=2` resolution study also **FAILS**: `config_a` (5.0 mm) `2.50` PASS,
**`config_b` (3.3 mm) run-out `2.30 < 2.40` FAIL**, `config_c` (2.5 mm) `3.30`
PASS. No band is widened. An independent second run of the same sweep on `mini-2` (`Elizabeths-Mac-Mini-2`,
`arm64`) reproduced every per-case metric and exit code identically. Every case's own reported metrics, exit code and
host are in [`plots/column_collapse_sweep_cases.csv`](plots/column_collapse_sweep_cases.csv);
the plotted metrics (with `sim_host`) are in
[`plots/column_collapse_results.csv`](plots/column_collapse_results.csv). The
figure was rendered on elizabeth-hpc from the mini-1 deposit profiles, because
the Macs' system `python3` (3.9) lacks `tomllib` and `matplotlib`.

`sweep.py` now runs end-to-end under that Python 3.9: TOML is read through
[`../toml_compat.py`](../toml_compat.py) (`tomllib` → `tomli` → a strict
stdlib subset reader, checked equal to `tomllib` on every example config with
`python3 examples/toml_compat.py --selftest`), and without `matplotlib` the
figure is skipped with a `WITHHELD-plot` message while every gate is still
evaluated from the CSVs. Re-run 2026-12-09 on `mini-1` with system Python 3.9
(wall 1127 s) and on elizabeth-hpc (x86_64 Linux, `uv` + matplotlib): all 8
cases and all 6 plotted gates give the same PASS/FAIL on both hosts, with the
same metrics except `a=6` height `1.49` (mini-1) vs `1.50` (Linux), both inside
`[1.22, 2.66]`. Both runs exit non-zero for the same two honest FAILs above.

Earlier revisions of this page reported `config_b` `2.50` PASS, `a=1` run-out
`1.45` and `a=6` `7.10 / 1.48`; current `main` does not reproduce those values.

| Case | expectation | run-out band | measured run-out | height band | measured height | result |
|---|---|---:|---:|---:|---:|---|
| `a=0.5` | positive experiment | `[0.60, 1.10]` | `0.73` (`0.72` CSV) | `[0.38, 0.62]` | `0.50` | PASS |
| `a=1` | positive experiment | `[1.20, 2.20]` | `1.35` | `[0.75, 1.25]` | `0.69` | **FAIL** |
| `a=2` (`config_a`, 5.0 mm) | accept | `[2.40, 3.60]` | `2.50` | `[0.80, 1.70]` | `0.99` | PASS |
| `a=2` (`config_b`, 3.3 mm, not plotted) | accept | `[2.40, 3.60]` | `2.30` | `[0.80, 1.70]` | `0.94` | **FAIL** |
| `a=2` (`config_c`, 2.5 mm, not plotted) | accept | `[2.40, 3.60]` | `3.30` | `[0.80, 1.70]` | `0.99` | PASS |
| `a=3` | accept | `[3.95, 4.78]` | `4.10` | `[0.95, 2.02]` | `1.17` | PASS |
| `a=6` | positive experiment | `[6.27, 7.59]` | `7.50` | `[1.22, 2.66]` | `1.49` | PASS |
| `a=2` negative control | reject | `[2.40, 3.60]` | `-0.10` | `[0.80, 1.70]` | `2.00` | PASS by rejection |

Root causes fixed in `soil_sph_physics` / `soil_sph_atom` / `examples/column_collapse`:
1. **Frozen-floor continuity-density ratcheting**: integrating `dρ/dt` on rigid
   floor particles drove spurious `~27 kPa` pressure spikes under `a=6`,
   levitating the front and disconnecting its μ(I) friction (`8.70` over-run).
   Replaced with Adami et al. (2012) hydrostatic pressure/stress extrapolation,
   symmetric short-range non-penetration repulsion (`r < 0.769 h`), and
   hemisphere-scaled Coulomb basal friction (`0.15 μ_s`) on disconnected
   (`ρ < ρ_c`) fluid-boundary pairs (all allocation-free SoA).
2. **Excessive Monaghan artificial viscosity**: `AV_ALPHA = 1.0, AV_BETA = 2.0`
   exceeded the `α_Π ≈ 0.1` target by 10x and scaled as
   `a^(-3/2)`, strangling `a=0.5` and `a=1`. Lowered to `0.08 / 0.60` alongside
   interior Marrone δ-SPH (`DELTA_SPH = 0.05`).
3. **Free-surface height & shallow-column geometry**: `main.rs` now measures
   the physical top surface `z + 0.5*spacing` (matching `hydrostatic_column`)
   with 1-layer toe threshold `min(spacing, 0.005)`, and `a=0.5`/`a=1` use
   `H0 = 0.05 m` (10 layers, `H_TOE/H0 = 0.10` matching `a=2`) with Jaky/Rankine
   `K_0` hydrostatic pre-release initialization.

Only `config_negctl.toml` inverts its verdict: it is deliberately wrong physics
and passes when the same a=2 experimental band rejects it.

`config_negctl.toml` is an over-frictional wrong-physics case. It must be
rejected by the same `a=2` band, proving the gate is capable of failing.

## MPI 1/2/4-rank invariance

Verify domain-decomposition invariance across `1x1x1`, `2x1x1`, and `4x1x1`
rank layouts on `config_a.toml`:

```bash
source ~/projects/.build-env
$BENCH_PYTHON examples/column_collapse/mpi_invariance.py
```

Measured 2026-12-09 on `mini-1` (`Elizabeths-Mac-Mini`, `arm64`, Darwin):
**PASS** across 1, 2, and 4 ranks with **`0.000e+00`** difference on
`profile_Linf`, `front_reach`, `h_max`, `max_speed`, and `max_t`
(`n_fluid = 300`, `runout_n = 2.50`, `height_n = 0.99`,
`front_reach = 0.087800 m`, `h_max = 0.024800 m`, `max_speed = 8.118e-2 m/s`,
`max_t = 5.635e-6 m²/s²`). Fixed by moving `sph_conduction` before
`sph_integrate_density` (so local and ghost neighbors read the same step-start
`ρ^n`) and using allocation-free register Neumaier compensated summation across
all four SPH gather passes. Summary CSV:
`plots/column_collapse_mpi_invariance.csv`.

## Follow-up physics ablations on `a=1` deposit height

*Historical record.* The numbers in this section were measured during the
ablation campaign and are kept as written. Current `main` does not reproduce
all of them: `config_b` now gives `2.30` (FAIL, not `2.50`) and `a=6` gives
`7.50` (not `7.10`). See the current sweep result above.

Controlled ablations on `mini-1` and `mini-2` (`aarch64-apple-darwin`)
investigated the `0.06 L0` height shortfall at `a=1` (`0.69` vs `[0.75, 1.25]`):
- **Interior-only Marrone et al. (2011) gradient-consistent δ-SPH (`DELTA_SPH = 0.05`,
  explicit `grad_rho_valid` for `det(B_i) > 0.75`)** using Bonet–Lok renormalized
  `⟨∇ρ_eff⟩^L` paired with `AV = (0.08, 0.60)` passes `a=0.5` (`0.73`), all three
  `a=2` resolutions (`config_a` `2.50`, `config_b` `2.50`, `config_c` `3.30`),
  `a=3` (`4.10` in `[3.95, 4.78]`), `a=6` (`7.10` in `[6.27, 7.59]`), and
  `footpad/sweep.py` (`n = 0.975`, `R² = 0.947`, `rise = 1454.2 Pa`, zero-g
  rejected), while `a=1` height stays at `0.69` (`0.71` at 15-layer resolution
  `H0 = L0 = 0.075 m`, ruling out resolution).
- **Bonet–Lok `B_i⁻¹` on `velgrad`, `dρ/dt`, or deviatoric `∇·s`**, **Balsara
  (1995) AV switch**, **`ρ >= ρ_c` floor**, and **higher `AV_ALPHA` (`0.18–0.30`)**:
  every mechanism that lifts `a=1` height into `[0.75, 1.25]` (`0.75–0.77`)
  simultaneously brakes `a=2` (`2.10–2.30` vs `[2.40, 3.60]`) and `a=3`
  (`3.50–3.90` vs `[3.95, 4.78]`) or over-runs `a=6` (`8.30–8.70`).
- **Static vs driven boundary separation** (`is_boundary = 1.0` static floor
  using Adami extrapolation vs `2.0` driven rigid plate keeping continuity
  density + constitutive stress) together with interior-only Marrone δ-SPH
  restored `footpad/sweep.py` to **PASS** (`n = 0.975`, `R² = 0.947`,
  `rise = 1454.2 Pa`, zero-g rejected).
