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

Current sweep result: `sweep.py` re-run 2026-12-26 on `x86_64` Linux after the floor
friction fix. **The sweep exits non-zero (FAIL).** 4/6 plotted cases PASS (`a=0.5`, `a=3`,
`a=6`, `a=2 negctl`) and 2/6 FAIL: `a=1` run-out `1.15 < 1.20` and height `0.72 < 0.75`, and
`a=2` run-out `2.30 < 2.40`, which was `2.50` PASS. `a=6` run-out is `7.50`, which was `7.90`
FAIL. In the `a=2` resolution study `config_b` still **FAILS** (3.3 mm, `2.10 < 2.40`). No
band is changed.

The floor now supplies its full friction, so coarse, thin deposits stop earlier. At 3.3 and
2.5 mm the `a=1` run-out is `1.27` and `1.65` (in band), and at 2.5 mm the `a=2` run-out is
`3.30` with either wall law. [`../VALIDATION.md`](../VALIDATION.md), section 4, has the
repeats and the base friction of the reference experiments.

At `a=6` the verdict is within the scatter of the case: seed temperatures changed by up to
1 % moved the run-out between `7.10` and `7.90` before this change.

Every case's own metrics and exit code are in
[`plots/column_collapse_sweep_cases.csv`](plots/column_collapse_sweep_cases.csv); the
plotted metrics are in
[`plots/column_collapse_results.csv`](plots/column_collapse_results.csv). For `a=0.5` the
two files give run-out `0.63` and `0.62`; both are in band.

Under Python 3.9 `sweep.py` reads TOML through
[`../toml_compat.py`](../toml_compat.py) (`tomllib` → `tomli` → a strict
stdlib subset reader, checked equal to `tomllib` on every example config with
`python3 examples/toml_compat.py --selftest`), and without `matplotlib` the
figure is skipped with a `WITHHELD-plot` message while every gate is still
evaluated from the CSVs.

| Case | expectation | run-out band | measured run-out | height band | measured height | result |
|---|---|---:|---:|---:|---:|---|
| `a=0.5` | positive experiment | `[0.60, 1.10]` | `0.63` (`0.62` CSV) | `[0.38, 0.62]` | `0.50` | PASS |
| `a=1` | positive experiment | `[1.20, 2.20]` | `1.15` | `[0.75, 1.25]` | `0.72` | **FAIL** |
| `a=2` (`config_a`, 5.0 mm) | accept | `[2.40, 3.60]` | `2.30` | `[0.80, 1.70]` | `1.06` | **FAIL** |
| `a=2` (`config_b`, 3.3 mm, not plotted) | accept | `[2.40, 3.60]` | `2.10` | `[0.80, 1.70]` | `0.99` | **FAIL** |
| `a=2` (`config_c`, 2.5 mm, not plotted) | accept | `[2.40, 3.60]` | `3.30` | `[0.80, 1.70]` | `1.01` | PASS |
| `a=3` | accept | `[3.95, 4.78]` | `4.10` | `[0.95, 2.02]` | `1.23` | PASS |
| `a=6` | positive experiment | `[6.27, 7.59]` | `7.50` | `[1.22, 2.66]` | `1.56` | PASS |
| `a=2` negative control | reject | `[2.40, 3.60]` | `-0.10` | `[0.80, 1.70]` | `2.00` | PASS by rejection |

Root causes fixed in `soil_sph_physics` / `soil_sph_atom` / `examples/column_collapse`:
1. **Frozen-floor continuity-density ratcheting**: integrating `dρ/dt` on rigid
   floor particles drove spurious `~27 kPa` pressure spikes under `a=6`,
   levitating the front and disconnecting its μ(I) friction (`8.70` over-run).
   Replaced with Adami et al. (2012) hydrostatic pressure extrapolation, a floor
   shear traction from the μ(I) return map at the extrapolated pressure, and symmetric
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

Measured 2026-12-26 on `x86_64` Linux: **FAIL** since the floor friction fix, for two reasons:

1. `config_a` now misses its run-out band (`2.30 < 2.40`) and exits non-zero, so the driver
   stops at the first rank count and leaves the 2026-12-25 values in its CSV.
2. Run directly, 1, 2 and 4 ranks give the same run-out, height, profile (`0.000e+00 m`),
   front reach and `max_t`, but `max_speed` is `5.030e-2`, `5.034e-2` and `5.013e-2 m/s`,
   outside the relative tolerance of `1e-4`.

The speed difference is amplified round-off, not a rank error. With the old and the new wall
law the first difference is about `10⁻³⁴ m/s`, in the thin `y` direction, and it grows
exponentially. After 10,000 steps the velocities differ by at most `3e-9 m/s` with the old
law and `7e-4 m/s` with the new one, and the positions by `1e-11 m` and `5e-7 m`.

## Follow-up physics ablations on `a=1` deposit height

*Historical record.* The numbers in this section were measured during the
ablation campaign and are kept as written. Current `main` does not reproduce
all of them: `config_a` now gives `2.30` and `config_b` `2.10` (both FAIL, not `2.50`), and
`a=6` gives `7.50` (not `7.10`). See the current sweep result above.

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
