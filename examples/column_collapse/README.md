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

Current sweep result: `sweep.py` re-run 2026-12-27 on `x86_64` Linux after the `config_b`
set-up was corrected. **The sweep exits non-zero (FAIL).** 2/6 plotted cases PASS (`a=6`,
`a=2 negctl`) and 4/6 FAIL with run-out below the band: `a=0.5` `0.58 < 0.60`, `a=1`
`1.15 < 1.20` (height `0.72 < 0.75` too), `a=2` `2.30 < 2.40` and `a=3` `3.90 < 3.95`. The
first, third and fourth were PASS (`0.73`, `2.50`, `4.10`). `a=6` run-out is `7.50`, which was
`7.90` FAIL. No band is changed. In the `a=2` resolution study `config_b` (3.3 mm) gives `2.90`,
PASS. It gave `2.10`, FAIL, until 2026-12-27, because its 15 mm floor depth and periodic width held
4.55 layers and left gaps; both are now 13.2 mm, four layers. That corrects the set-up and says
nothing about the walls: the averaged walls pass the corrected case too, with `3.10`.

Walls now supply their full friction, so coarse, thin deposits stop earlier, each by about one
profile bin. Finer spacing moves the run-out more: `a=0.5` gives `0.73` at 3.3 mm, and at 2.5 mm
`a=1`, `2` and `3` give `1.55`, `3.10` and `4.90`. The averaged walls used until 2026-12-25 gave
`1.75`, `3.30` and `5.10` there, so `a=3` ends above the band with either. Compared with columns
on a bed of real parcels, the present floor spreads the deposit 0 to 6 % too far and the
averaged one 7 to 17 %. [`../VALIDATION.md`](../VALIDATION.md), section 4, has the tables and the
base friction of the reference experiments.

At `a=6` the verdict is within the scatter of the case: seed temperatures changed by up to
1 % moved the run-out between `7.10` and `7.90` before this change.

Every case's own metrics and exit code are in
[`plots/column_collapse_sweep_cases.csv`](plots/column_collapse_sweep_cases.csv); the
plotted metrics are in
[`plots/column_collapse_results.csv`](plots/column_collapse_results.csv). For `a=0.5` the
two files give run-out `0.58` and `0.57`; both miss the band.

Under Python 3.9 `sweep.py` reads TOML through
[`../toml_compat.py`](../toml_compat.py) (`tomllib` → `tomli` → a strict
stdlib subset reader, checked equal to `tomllib` on every example config with
`python3 examples/toml_compat.py --selftest`), and without `matplotlib` the
figure is skipped with a `WITHHELD-plot` message while every gate is still
evaluated from the CSVs.

| Case | expectation | run-out band | measured run-out | height band | measured height | result |
|---|---|---:|---:|---:|---:|---|
| `a=0.5` | positive experiment | `[0.60, 1.10]` | `0.58` | `[0.38, 0.62]` | `0.50` | **FAIL** |
| `a=1` | positive experiment | `[1.20, 2.20]` | `1.15` | `[0.75, 1.25]` | `0.72` | **FAIL** |
| `a=2` (`config_a`, 5.0 mm) | accept | `[2.40, 3.60]` | `2.30` | `[0.80, 1.70]` | `1.07` | **FAIL** |
| `a=2` (`config_b`, 3.3 mm, not plotted) | accept | `[2.40, 3.60]` | `2.90` | `[0.80, 1.70]` | `1.04` | PASS (corrected set-up; `2.10` FAIL before) |
| `a=2` (`config_c`, 2.5 mm, not plotted) | accept | `[2.40, 3.60]` | `3.10` | `[0.80, 1.70]` | `1.03` | PASS |
| `a=3` | accept | `[3.95, 4.78]` | `3.90` | `[0.95, 2.02]` | `1.23` | **FAIL** |
| `a=6` | positive experiment | `[6.27, 7.59]` | `7.50` | `[1.22, 2.66]` | `1.56` | PASS |
| `a=2` negative control | reject | `[2.40, 3.60]` | `-0.10` | `[0.80, 1.70]` | `2.00` | PASS by rejection |

Root causes fixed in `soil_sph_physics` / `soil_sph_atom` / `examples/column_collapse`:
1. **Frozen-floor continuity-density ratcheting**: integrating `dρ/dt` on rigid
   floor particles drove spurious `~27 kPa` pressure spikes under `a=6`,
   levitating the front and disconnecting its μ(I) friction (`8.70` over-run).
   Replaced with Adami et al. (2012) hydrostatic pressure extrapolation, a floor
   that carries its own μ(I) stress at the extrapolated pressure, and symmetric
   short-range non-penetration repulsion (`r < 0.769 h`).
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

Measured 2026-12-26 on `x86_64` Linux: **PASS.** The gate always runs all three layouts and compares ranks only; whether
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

Summary CSV: `plots/column_collapse_mpi_invariance.csv`.

## Follow-up physics ablations on `a=1` deposit height

*Historical record.* The numbers in this section were measured during the
ablation campaign and are kept as written. Current `main` does not reproduce
all of them: `config_a` now gives `2.30` (FAIL, not `2.50`), `config_b` `2.90` with a corrected set-up, and
`a=6` gives `7.50` (not `7.10`). See the current sweep result above.

Controlled ablations on `macos-arm64-a` and `macos-arm64-b` (`aarch64-apple-darwin`)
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
