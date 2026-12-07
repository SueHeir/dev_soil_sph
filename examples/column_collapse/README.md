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

Current independently reproducible sweep result (measured on
`Elizabeths-Mac-Mini-2`, `arm64`, with interior-only Marrone δ-SPH
`DELTA_SPH = 0.05`, `det(B_i) > 0.75`, and unrenormalized `velgrad`): **3/6
plotted cases PASS (`a=0.5`, `a=2`, `a=2 negctl`), all three `a=2` resolutions
PASS (`config_a` 2.50, `config_b` 2.50, `config_c` 3.10), and 3/6 plotted cases
honestly FAIL (`a=1` height `0.70 < 0.75`, `a=3` run-out `3.90 < 3.95` by 1 bin,
`a=6` run-out `7.70 > 7.59` by 1 bin)**. With `DELTA_SPH = 0.0`, `a=0.5`,
`a=2` (`a/b/c`), `a=3` (`4.10`), and `a=6` (`7.50`) all pass (leaving only
`a=1` height `0.70`), but `footpad` fails (`n = 0.663`, `R² = 0.840`). No band
is widened.

| Case | expectation | run-out band | measured run-out | height band | measured height | result |
|---|---|---:|---:|---:|---:|---|
| `a=0.5` | positive experiment | `[0.60, 1.10]` | `0.73` (`0.72` CSV) | `[0.38, 0.62]` | `0.50` | PASS |
| `a=1` | positive experiment | `[1.20, 2.20]` | `1.45` | `[0.75, 1.25]` | `0.70` | **FAIL** |
| `a=2` | accept | `[2.40, 3.60]` | `2.50` | `[0.80, 1.70]` | `1.02` | PASS |
| `a=3` | accept | `[3.95, 4.78]` | `3.90` | `[0.95, 2.02]` | `1.23` | **FAIL** |
| `a=6` | positive experiment | `[6.27, 7.59]` | `7.70` | `[1.22, 2.66]` | `1.56` | **FAIL** |
| `a=2` negative control | reject | `[2.40, 3.60]` | `-0.10` | `[0.80, 1.70]` | `2.00` | PASS by rejection |

Root causes fixed in `sph_physics` / `sph_atom` / `examples/column_collapse`:
1. **Frozen-floor continuity-density ratcheting**: integrating `dρ/dt` on rigid
   floor particles drove spurious `~27 kPa` pressure spikes under `a=6`,
   levitating the front and disconnecting its μ(I) friction (`8.70` over-run).
   Replaced with Adami et al. (2012) hydrostatic pressure/stress extrapolation,
   symmetric short-range non-penetration repulsion (`r < 0.769 h`), and
   hemisphere-scaled Coulomb basal friction (`0.15 μ_s`) on disconnected
   (`ρ < ρ_c`) fluid-boundary pairs (all allocation-free SoA).
2. **Excessive Monaghan artificial viscosity**: `AV_ALPHA = 1.0, AV_BETA = 2.0`
   exceeded `docs/physics-design.md` §4 (`α_Π ≈ 0.1`) by 10x and scaled as
   `a^(-3/2)`, strangling `a=0.5` and `a=1`. Lowered to `0.10 / 0.20`.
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

Measured on `Elizabeths-Mac-Mini-2` (`aarch64-apple-darwin`): **PASS** across
1, 2, and 4 ranks with **`0.000e+00`** difference on `profile_Linf`,
`front_reach`, `h_max`, `max_speed`, and `max_t` (`n_fluid = 300`,
`runout_n = 2.50`, `height_n = 1.02`, `front_reach = 0.087200 m`,
`h_max = 0.025600 m`). Fixed by moving `sph_conduction` before
`sph_integrate_density` (so local and ghost neighbors read the same step-start
`ρ^n`) and using allocation-free register Neumaier compensated summation across
all four SPH gather passes. Summary CSV:
`plots/column_collapse_mpi_invariance.csv`.

## Follow-up physics ablations on `a=1` deposit height

Controlled ablations on `mini-1` and `mini-2` (`aarch64-apple-darwin`)
investigated the `0.05 L0` height shortfall at `a=1` (`0.70` vs `[0.75, 1.25]`):
- **Interior-only Marrone et al. (2011) gradient-consistent δ-SPH (`DELTA_SPH = 0.05`,
  `det(B_i) > 0.75`)** using Bonet–Lok renormalized `⟨∇ρ_eff⟩^L` lifts
  `hydrostatic_column` `dp/dz` ratio from `0.8208` to `0.9824`, keeps all three
  `a=2` resolutions (`config_a` `2.50`, `config_b` `2.50`, `config_c` `3.10`)
  and `a=0.5` (`0.72`) inside band, and passes `footpad/sweep.py` (`n = 1.080`,
  `R² = 0.930`, `rise = 1465.8 Pa`, zero-g rejected), while keeping `a=1` at
  `0.70` (`0.71` at 15-layer resolution `H0 = L0 = 0.075 m`, ruling out
  resolution) and leaving 1-bin edge misses at `a=3` (`3.90` vs `[3.95, 4.78]`)
  and `a=6` (`7.70` vs `[6.27, 7.59]`).
- **Bonet–Lok `B_i⁻¹` on `velgrad`, `dρ/dt`, or deviatoric `∇·s`**, **Balsara
  (1995) AV switch**, **`ρ >= ρ_c` floor**, and **higher `AV_ALPHA` (`0.18–0.30`)**:
  every mechanism that lifts `a=1` height into `[0.75, 1.25]` (`0.75–0.77`)
  simultaneously brakes `a=2` (`2.10–2.30` vs `[2.40, 3.60]`) and `a=3`
  (`3.50–3.90` vs `[3.95, 4.78]`) or over-runs `a=6` (`8.30–8.70`).
- **Static vs driven boundary separation** (`is_boundary = 1.0` static floor
  using Adami extrapolation vs `2.0` driven rigid plate keeping continuity
  density + constitutive stress) together with interior-only Marrone δ-SPH
  restored `footpad/sweep.py` to **PASS** (`n = 1.080`, `R² = 0.930`,
  `rise = 1465.8 Pa`, zero-g rejected).
