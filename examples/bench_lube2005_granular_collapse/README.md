# Lube et al. (2005) 2D Granular Column Collapse (`bench_lube2005_granular_collapse`)

Track C experimental paper benchmark replicating 1:1 **G. Lube, H. E. Huppert,
R. S. J. Sparks & A. Freundt (2005)**, *"Collapses of two-dimensional granular
columns"*, *Physical Review E* **72**, 041301
([DOI 10.1103/PhysRevE.72.041301](https://doi.org/10.1103/PhysRevE.72.041301)).

## Exact Experimental Parameters (PDF Tables I & II)

- **Series:** Series A symmetric quasi-2D spreading (`x ∈ [-L_0, +L_0]`, Fig. 1a).
- **Material:** Coarse quartz sand (Table I):
  - Solid grain density `ρ_s = 2600 kg/m³` (`2.6 g/cm³`)
  - Mean grain size `d = 1.5 mm`
  - Angle of repose `θ_r = 31°` → static friction `μ_s = tan(31°) = 0.6009`
- **Channel / column geometry** (Table II, Series A coarse quartz sand):
  - Initial basal half-length `L_0 = d_i = 4.8 cm = 0.048 m`
  - Aspect ratios `a = H_0 / L_0 ∈ {0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0}` plus an
    over-frictional `a = 2.0` negative control (`μ_s = 2.0, μ_2 = 2.5`,
    `[validation] expect = "reject"`).
  - Quasi-2D periodic-`y` slab (`Δy = 3 Δx = 0.012 m ≥ 2h`, `Δx = 4 mm`,
    `dt = 2.0×10⁻⁵ s`).
- **μ(I) closure parameters** (not measured in Lube 2005; standard GDR MiDi 2004 /
  Jop et al. 2006 values): `Φ_c = 0.60` (`ρ_c = 1560 kg/m³`), `μ_2 = 0.86`
  (`μ_s + 0.26`), `I_0 = 0.28`, `ν = 0.30`, `e = 0.70`, `K = 3.90×10⁶ Pa`
  (`c_s = 50 m/s`).

## Running the Benchmark

```bash
cargo run --release --example bench_lube2005_granular_collapse -- \
    examples/bench_lube2005_granular_collapse/config_a2.toml
python3 examples/bench_lube2005_granular_collapse/sweep.py
```

## Results (2026-12-26, `x86_64` Linux)

**6/8 cases PASS** (`a = 1.0, 1.5, 2.0, 3.0, 5.0, 7.0`). `a = 0.5` **FAILS** runout
(`0.458 < 0.510`) and duration (`3.074 > 2.917`, was `2.859`) at 6-layer vertical resolution
(`H_0 = 24 mm`, `Δx = 4 mm`). The `a = 2.0` negative control **FAILS**: it is not rejected.

These values follow the floor friction fix, which lets the floor supply its full friction.
Runout before → after: `1.125 → 1.042` (`a = 1`), `1.875 → 1.625` (`1.5`), `2.792 → 2.542`
(`2`), `3.792 → 3.958` (`3`), `5.458 → 5.625` (`5`), `6.958 → 6.792` (`7`). Lube et al. used
a paper-covered wooden base, found the same runout on sandpaper, and saw the main flow ride
over deposited grains, so a floor as rough as the bed is the right model.

`a = 7.0` ran on 2 MPI ranks, as in the earlier records, and passes with `t_∞ = 6.576` (was
`6.505`). A serial run gives `6.505` and misses `6.548`; one front sample is `0.071` in these
units, so the verdict is within scatter.

**Negative control.** The over-frictional control (`μ_s = 2.0`) is accepted by the bands at
the shipped seed temperature, so it fails. Its outcome is scatter: the pile still moves at
`0.36–1.1 m/s` when it is measured, and seed temperatures changed by 0.01 % to 1 % give

| Seed temperature (`×10⁻⁵`) | `1.0` | `1.0001` | `1.001` | `1.01` | `0.99` | `0.999` |
|---|---:|---:|---:|---:|---:|---:|
| Runout, old wall law | `2.042` | `1.875` | `1.708` | `1.792` | `2.292` | `2.125` |
| Rejected? | yes | yes | yes | yes | **no** | yes |
| Runout, new wall law | `3.042` | `1.875` | `2.125` | `2.542` | `1.792` | `1.958` |
| Rejected? | **no** | yes | yes | yes | yes | yes |

One run in six is wrongly accepted with either law, so this control did not reliably show
that the gate can fail before the change either. The gate and its config are unchanged.

| Case | `(L_∞ − L_0)/L_0` | Runout band | `H_∞/L_0` | Height band | `t_∞/√(L_0/g)` | Duration band | `A_n` (`>2.8`: `[0.30, 0.44]`) | Result |
|---|---:|---|---:|---|---:|---|---:|---|
| `a=0.5` | `0.458` | `[0.510, 0.920]` | `0.500` | `[0.425, 0.575]` | `3.074` | `[1.750, 2.917]` | `0.689` (diag) | **FAIL** |
| `a=1.0` | `1.042` | `[1.020, 1.840]` | `0.905` | `[0.850, 1.150]` | `3.145` | `[2.475, 4.125]` | `0.552` (diag) | **PASS** |
| `a=1.5` | `1.625` | `[1.530, 2.760]` | `1.091` | `[1.000, 1.488]` | `3.574` | `[3.031, 5.052]` | `0.530` (diag) | **PASS** |
| `a=2.0` | `2.542` | `[2.145, 3.747]` | `1.226` | `[1.122, 1.669]` | `4.074` | `[3.500, 5.834]` | `0.469` (diag) | **PASS** |
| `a=3.0` | `3.958` | `[3.359, 5.263]` | `1.504` | `[1.319, 1.963]` | `4.932` | `[4.287, 7.145]` | `0.409` | **PASS** |
| `a=5.0` | `5.625` | `[4.722, 7.398]` | `1.858` | `[1.618, 2.408]` | `5.790` | `[5.534, 9.224]` | `0.414` | **PASS** |
| `a=7.0` | `6.792` | `[5.910, 9.258]` | `2.122` | `[1.851, 2.755]` | `6.576` | `[6.548, 10.914]` | `0.431` | **PASS** |
| `a=2.0 neg` | `3.042` | `[2.145, 3.747]` | `1.617` | `[1.122, 1.669]` | `5.432` | `[3.500, 5.834]` | `0.356` (diag) | **FAIL (not rejected)** |

![Lube 2005 scaling and front kinematics](plots/lube2005_scaling.png)

![Lube 2005 transient and self-similar profiles](plots/lube2005_profiles.png)

## `a = 0.5` matched vertical-resolution study

Question: is the `a = 0.5` runout shortfall (`0.458 < 0.510`) a vertical
resolution artefact or a constitutive (μ(I) closure) one? Three runs differ
**only** in particle spacing `Δx` (fluid column, frozen floor and smoothing
length `h = 1.3 Δx` all scale with it) and in `dt`, which is scaled so the
acoustic Courant number `c_s dt/Δx = 0.25` is unchanged. Material, geometry,
domain, simulated time (`0.36 s`) and every pass band are identical; no band
was touched. Configs: `config_a0p5.toml` (baseline), `config_a0p5_dx3.toml`,
`config_a0p5_dx2.toml`. Summary: `plots/lube2005_a0p5_resolution.csv`.

| `Δx` | Layers over `H_0 = 24 mm` | Particles | `(L_∞ − L_0)/L_0` (`[0.510, 0.920]`) | toe @ fixed 2 mm (diag) | `H_∞/L_0` (`[0.425, 0.575]`) | `t_95/√(L_0/g)` (`[1.750, 2.917]`) | `t_98` (diag) | `A_n` (diag) | Result |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 4 mm | 6 | 432 | `0.458` | `0.458` | `0.500` | `3.074` | `3.288` | `0.689` | **FAIL** (runout, duration) |
| 3 mm | 8 | 1024 | `0.406` | `0.406` | `0.500` | `3.002` | `4.182` | `0.713` | **FAIL** (runout, duration) |
| 2 mm | 12 | 3456 | `0.562` | `0.438` | `0.500` | `2.323` | `2.502` | `0.642` | **PASS** (all bands) |

(Before the floor friction fix the runouts were `0.458 / 0.469 / 0.604`. Lube Series A centre `1.2 a = 0.600`; `3.3 a^{1/2} = 2.333`. Before the stress fixes the
runouts were `0.458 / 0.469 / 0.562` with either toe threshold.)

![a = 0.5 resolution study](plots/lube2005_a0p5_resolution.png)

**Finding.** Refining to 12 vertical layers, with no constitutive change, moves runout
from `0.458` to `0.562` and brings `t_95` into the band, so the 6-layer miss depends on
resolution. The central height does not (`0.500` on all three rungs).

**What it does not show.**

1. **The 12-layer PASS depends on the toe threshold.** With the gate's `0.5 Δx` the runout
   is `0.562`; with a fixed 2 mm it is `0.438`, below the band. The extra runout is a sheet
   about one particle thick, comparable to the `d = 1.5 mm` grain.
2. **Not converged.** The runout falls and then rises (`-0.052`, then `+0.156`), the three-point
   Richardson fit has no solution (`nan` in the CSV's diagnostic row), and no `Δx → 0` value
   is claimed. The 16-layer (`Δx = 1.5 mm`) rung was **WITHHELD** for time.
3. **`t_95` is not converged either** (`3.074 / 3.002 / 2.323`): only the 12-layer rung is in
   the duration band.
4. The aspect-ratio table keeps `a = 0.5` at the common `Δx = 4 mm` and stays **FAIL**.
   `sweep.py` runs the full ladder and also fails while the 6- and 8-layer rungs miss.
