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
`Elizabeths-Mac-Mini-2`, `arm64`): **5/6 plotted cases PASS, 1/6 FAIL (`a=1`
height)**. All three original run-out misses (`a=0.5`, `a=1`, `a=6`) and all
three `a=2` resolutions (`config_a` 2.50, `config_b` 2.50, `config_c` 3.30) now
sit inside the Lube/Lajeunesse run-out envelope; `a=1` deposit height (`0.70`)
remains `0.05 L0` below the `[0.75, 1.25]` linear lower bound, so the sweep
stays honestly red without widening any band.

| Case | expectation | run-out band | measured run-out | height band | measured height | result |
|---|---|---:|---:|---:|---:|---|
| `a=0.5` | positive experiment | `[0.60, 1.10]` | `0.73` (`0.72` CSV) | `[0.38, 0.62]` | `0.49` | PASS |
| `a=1` | positive experiment | `[1.20, 2.20]` | `1.45` | `[0.75, 1.25]` | `0.70` | **FAIL** |
| `a=2` | accept | `[2.40, 3.60]` | `2.50` | `[0.80, 1.70]` | `0.99` | PASS |
| `a=3` | accept | `[3.95, 4.78]` | `4.10` | `[0.95, 2.02]` | `1.18` | PASS |
| `a=6` | positive experiment | `[6.27, 7.59]` | `7.50` | `[1.22, 2.66]` | `1.57` | PASS |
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

Measured on `Elizabeths-Mac-Mini-2` (`arm64`): `n_fluid = 300`, `runout_n = 2.50`,
`height_n = 0.99`, `front_reach = 0.087100 m`, `h_max = 0.024800 m` match with
`0.000e+00 m` difference across 1, 2, and 4 ranks, while `profile_Linf = 1.000e-05 m`
(1 ULP of `{:.5}` CSV rounding) and `max_speed` diff `1.2e-4`–`1.6e-4 m/s`
exceed the tight `1e-6 m` / `1e-4` rel tolerances at lower AV (`AV_ALPHA = 0.10`)
due to floating-point neighbor summation-order sensitivity. Summary CSV:
`plots/column_collapse_mpi_invariance.csv`.
