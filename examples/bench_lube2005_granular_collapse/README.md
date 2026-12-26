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

**5/8 cases PASS** (`a = 1.5, 2.0, 3.0, 5.0` and the `a = 2.0` negative control).
`a = 0.5` **FAILS** runout (`0.375 < 0.510`) at 6-layer vertical resolution (`H_0 = 24 mm`,
`Δx = 4 mm`), `a = 1.0` **FAILS** runout (`0.958 < 1.020`; `0.990` at 3 mm and
`1.396` at 2 mm, equal to the values with the averaged walls used until 2026-12-25), and `a = 7.0`
**FAILS** duration (`6.433 < 6.548`).

These values follow the granular wall update, which lets the floor supply its full friction.
Runout before → after: `0.458 → 0.375` (`a = 0.5`), `1.125 → 0.958` (`1`), `1.875 → 1.792`
(`1.5`), `2.792 → 2.208` (`2`), `3.792 → 3.708` (`3`), `5.458 → 5.375` (`5`), `6.958 → 6.708`
(`7`). Lube et al. used a paper-covered wooden base, found the same runout on sandpaper, and
saw the main flow ride over deposited grains, so a floor as rough as the bed is the right
model.

`a = 7.0` ran on 2 MPI ranks, as in the earlier records (duration was `6.505`). One front
sample is `0.071` in these units, and a serial run was not repeated.

**Negative control.** The over-frictional control (`μ_s = 2.0`) still moves when it is
measured, so its runout scatters. Sixteen seed temperatures (changed by up to 2 %) per wall
model give:

| Wall model | Wrongly accepted | Runout range (band starts at `2.145`) |
|---|---:|---:|
| averaged stress (until 2026-12-25) | 3 of 16 | not recorded for every run |
| own shear, rest averaged (intermediate) | 1 of 16 | `1.625–3.042` |
| own stress (current) | 0 of 16 | `1.708–2.125` |

The largest current value is one profile bin below the band, so the margin is thin.

| Case | `(L_∞ − L_0)/L_0` | Runout band | `H_∞/L_0` | Height band | `t_∞/√(L_0/g)` | Duration band | `A_n` (`>2.8`: `[0.30, 0.44]`) | Result |
|---|---:|---|---:|---|---:|---|---:|---|
| `a=0.5` | `0.375` | `[0.510, 0.920]` | `0.500` | `[0.425, 0.575]` | `2.716` | `[1.750, 2.917]` | `0.739` (diag) | **FAIL** |
| `a=1.0` | `0.958` | `[1.020, 1.840]` | `0.914` | `[0.850, 1.150]` | `3.002` | `[2.475, 4.125]` | `0.556` (diag) | **FAIL** (was PASS) |
| `a=1.5` | `1.792` | `[1.530, 2.760]` | `1.098` | `[1.000, 1.488]` | `3.503` | `[3.031, 5.052]` | `0.491` (diag) | **PASS** |
| `a=2.0` | `2.208` | `[2.145, 3.747]` | `1.239` | `[1.122, 1.669]` | `4.146` | `[3.500, 5.834]` | `0.512` (diag) | **PASS** |
| `a=3.0` | `3.708` | `[3.359, 5.263]` | `1.488` | `[1.319, 1.963]` | `4.861` | `[4.287, 7.145]` | `0.437` | **PASS** |
| `a=5.0` | `5.375` | `[4.722, 7.398]` | `1.850` | `[1.618, 2.408]` | `5.647` | `[5.534, 9.224]` | `0.434` | **PASS** |
| `a=7.0` | `6.708` | `[5.910, 9.258]` | `2.129` | `[1.851, 2.755]` | `6.433` | `[6.548, 10.914]` | `0.436` | **FAIL** |
| `a=2.0 neg` | `1.875` | `[2.145, 3.747]` | `1.389` | `[1.122, 1.669]` | `4.646` | `[3.500, 5.834]` | `0.580` (diag) | **PASS (rejected)** |

![Lube 2005 scaling and front kinematics](plots/lube2005_scaling.png)

![Lube 2005 transient and self-similar profiles](plots/lube2005_profiles.png)

## `a = 0.5` matched vertical-resolution study

Question: is the `a = 0.5` runout shortfall (`0.375 < 0.510`) a vertical
resolution artefact or a constitutive (μ(I) closure) one? Three runs differ
**only** in particle spacing `Δx` (fluid column, frozen floor and smoothing
length `h = 1.3 Δx` all scale with it) and in `dt`, which is scaled so the
acoustic Courant number `c_s dt/Δx = 0.25` is unchanged. Material, geometry,
domain, simulated time (`0.36 s`) and every pass band are identical; no band
was touched. Configs: `config_a0p5.toml` (baseline), `config_a0p5_dx3.toml`,
`config_a0p5_dx2.toml`. Summary: `plots/lube2005_a0p5_resolution.csv`.

| `Δx` | Layers over `H_0 = 24 mm` | Particles | `(L_∞ − L_0)/L_0` (`[0.510, 0.920]`) | toe @ fixed 2 mm (diag) | `H_∞/L_0` (`[0.425, 0.575]`) | `t_95/√(L_0/g)` (`[1.750, 2.917]`) | `t_98` (diag) | `A_n` (diag) | Result |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 4 mm | 6 | 432 | `0.375` | `0.375` | `0.500` | `2.716` | `3.002` | `0.739` | **FAIL** (runout) |
| 3 mm | 8 | 1024 | `0.469` | `0.469` | `0.500` | `2.359` | `2.573` | `0.687` | **FAIL** (runout) |
| 2 mm | 12 | 3456 | `0.521` | `0.479` | `0.500` | `2.359` | `2.609` | `0.660` | **PASS** (all bands) |

(Before the granular wall update the runouts were `0.458 / 0.469 / 0.604`. Lube Series A centre `1.2 a = 0.600`; `3.3 a^{1/2} = 2.333`. Before the stress fixes the
runouts were `0.458 / 0.469 / 0.562` with either toe threshold.)

![a = 0.5 resolution study](plots/lube2005_a0p5_resolution.png)

**Finding.** Refining to 12 vertical layers, with no constitutive change, moves runout
from `0.375` to `0.521`, inside the band, so the 6-layer miss depends on
resolution. The central height does not (`0.500` on all three rungs).

**What it does not show.**

1. **The 12-layer PASS depends on the toe threshold.** With the gate's `0.5 Δx` the runout
   is `0.521`; with a fixed 2 mm it is `0.479`, below the band. The extra runout is a sheet
   about one particle thick, comparable to the `d = 1.5 mm` grain.
2. **Not converged.** The runout rises by `+0.094`, then `+0.052`. The three-point Richardson
   value in the CSV's diagnostic row (`0.546`) is not claimed as a limit. The 16-layer
   (`Δx = 1.5 mm`) rung was **WITHHELD** for time.
3. **`t_95`** falls from `2.716` to `2.359` at 3 mm and stays there; it is in the band on all
   three rungs.
4. The aspect-ratio table keeps `a = 0.5` at the common `Δx = 4 mm` and stays **FAIL**.
   `sweep.py` runs the full ladder and also fails while the 6- and 8-layer rungs miss.
