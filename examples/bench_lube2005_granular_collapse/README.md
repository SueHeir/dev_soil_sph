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

## Results (`mini-1` / `mini-2`, `aarch64-apple-darwin`)

**7/8 cases PASS all four Lube et al. (2005) quantitative observables**
(`a = 1.0, 1.5, 2.0, 3.0, 5.0, 7.0` and `a = 2.0` negative control); **`a = 0.5`
honestly FAILS** runout (`0.458 < 0.510`) and arrest time (`2.931 > 2.917`) at
6-layer vertical resolution (`H_0 = 24 mm`, `Δx = 4 mm`), while hitting
`H_∞/L_0 = 0.496` vs exact `0.500`.

| Case | `(L_∞ − L_0)/L_0` | Runout band | `H_∞/L_0` | Height band | `t_∞/√(L_0/g)` | Duration band | `A_n` (`>2.8`: `[0.30, 0.44]`) | Result |
|---|---:|---|---:|---|---:|---|---:|---|
| `a=0.5` | `0.458` | `[0.510, 0.920]` | `0.496` | `[0.425, 0.575]` | `2.931` | `[1.750, 2.917]` | `0.687` (diag) | **FAIL** |
| `a=1.0` | `1.125` | `[1.020, 1.840]` | `0.878` | `[0.850, 1.150]` | `3.503` | `[2.475, 4.125]` | `0.537` (diag) | **PASS** |
| `a=1.5` | `1.875` | `[1.530, 2.760]` | `1.072` | `[1.000, 1.488]` | `3.860` | `[3.031, 5.052]` | `0.494` (diag) | **PASS** |
| `a=2.0` | `2.542` | `[2.145, 3.747]` | `1.212` | `[1.122, 1.669]` | `4.146` | `[3.500, 5.834]` | `0.475` (diag) | **PASS** |
| `a=3.0` | `3.875` | `[3.359, 5.263]` | `1.470` | `[1.319, 1.963]` | `5.004` | `[4.287, 7.145]` | `0.426` | **PASS** |
| `a=5.0` | `5.625` | `[4.722, 7.398]` | `1.832` | `[1.618, 2.408]` | `6.076` | `[5.534, 9.224]` | `0.419` | **PASS** |
| `a=7.0` | `6.875` | `[5.910, 9.258]` | `2.120` | `[1.851, 2.755]` | `6.648` | `[6.548, 10.914]` | `0.429` | **PASS** |
| `a=2.0 neg` | `1.625` | `[2.145, 3.747]` | `1.428` | `[1.122, 1.669]` | `5.361` | `[3.500, 5.834]` | `0.617` (diag) | **PASS (rejected)** |

![Lube 2005 scaling and front kinematics](plots/lube2005_scaling.png)

![Lube 2005 transient and self-similar profiles](plots/lube2005_profiles.png)

## `a = 0.5` matched vertical-resolution study (`mini-2`, `aarch64-apple-darwin`)

Question: is the `a = 0.5` runout shortfall (`0.458 < 0.510`) a vertical
resolution artefact or a constitutive (μ(I) closure) one? Three runs differ
**only** in particle spacing `Δx` (fluid column, frozen floor and smoothing
length `h = 1.3 Δx` all scale with it) and in `dt`, which is scaled so the
acoustic Courant number `c_s dt/Δx = 0.25` is unchanged. Material, geometry,
domain, simulated time (`0.36 s`) and every pass band are identical; no band
was touched. Configs: `config_a0p5.toml` (baseline), `config_a0p5_dx3.toml`,
`config_a0p5_dx2.toml`. Summary: `plots/lube2005_a0p5_resolution.csv`.

| `Δx` | Layers over `H_0 = 24 mm` | Particles | `(L_∞ − L_0)/L_0` (`[0.510, 0.920]`) | toe @ fixed 2 mm (diag) | `H_∞/L_0` (`[0.425, 0.575]`) | `t_95/√(L_0/g)` (`[1.750, 2.917]`) | `t_98` (diag) | `A_n` (diag) | Wall (mini-2) | Result |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 4 mm | 6 | 432 | `0.458` | `0.458` | `0.496` | `2.931` | `3.288` | `0.687` | 164 s | **FAIL** (runout, duration) |
| 3 mm | 8 | 1024 | `0.469` | `0.469` | `0.499` | `3.645` | `4.557` | `0.678` | 422 s | **FAIL** (runout, duration) |
| 2 mm | 12 | 3456 | `0.562` | `0.562` | `0.499` | `2.538` | `3.002` | `0.645` | 2424 s | **PASS** (all bands) |

(Lube Series A centre `1.2 a = 0.600`; `3.3 a^{1/2} = 2.333`. The binary prints
runout `0.563` at `Δx = 2 mm`; the committed CSV value `0.562` comes from
`plot_results.py`, which folds the same profile with the same contiguous-toe
rule and differs in the last digit only. Wall times are three runs sharing
mini-2 concurrently.)

![a = 0.5 resolution study](plots/lube2005_a0p5_resolution.png)

**Finding.** Refining to 12 vertical layers, with no constitutive change,
moves runout from `0.458` to `0.562` (inside the band, 6% below Series A
`0.600`) and the `t_95` arrest time into the band. A pure constitutive deficit
would not respond to spacing like that, so **the 6-layer FAIL is a resolution
artefact rather than evidence that the μ(I) closure under-predicts shallow
runout**. Two checks support that reading:

- It is **not a toe-detection artefact**: the toe threshold is `0.5 Δx`,
  which shrinks with `Δx`, but a fixed absolute 2 mm threshold gives the same
  runouts (`0.458 / 0.469 / 0.562`). The outermost-particle reach follows the
  same trend (`0.422 / 0.479 / 0.572`).
- The central height is resolution-independent (`0.496 / 0.499 / 0.499`
  against an exact `0.500`), so the column core is undisturbed at every
  resolution, as Lube observes for `a < 1.15`.

**What it does not show (honest weakness).**

1. **Not converged.** The increments are `+0.011` (6→8 layers) and `+0.093`
   (8→12 layers). They grow rather than shrink, so the ladder is not in the
   asymptotic range. The three-point Richardson fit has no solution
   (`nan` in the CSV's diagnostic row), and no `Δx → 0` value is claimed. A
   constitutive contribution to the remaining `0.562` vs `0.600` gap cannot be
   ruled out until a 16-layer (`Δx = 1.5 mm`) rung shows the runout levelling
   off. That rung was **WITHHELD**: it needs about 2.4× the `Δx = 2 mm` cost
   (`~100 min` on one mini-2 core), which did not fit this goal's time budget.
2. **The extra runout is carried by a thin sheet.** At `Δx = 2 mm` the
   deposit beyond `x/L_0 ≈ 1.42` is a single particle layer (free surface
   `h ≈ 2.0–2.8 mm`, comparable to the `d = 1.5 mm` grain). A 3 mm threshold would put the toe
   back at `0.396`. Lube measure runout to the deposit edge, so the 2 mm and
   `0.5 Δx` thresholds are the right comparison, but the PASS depends on that
   grain-scale sheet.
3. **`t_95` is not monotone in `Δx`** (`2.931 / 3.645 / 2.538`). The 8-layer
   run has slow late creep of the front (`t_98 = 4.557`), so the duration gate
   at `a = 0.5` is sensitive to small late front motion and should not be read
   as converged either.
4. The headline aspect-ratio table above keeps `a = 0.5` at the common
   `Δx = 4 mm` and stays **FAIL**. `sweep.py` runs the full ladder and also
   fails while the 6- and 8-layer rungs miss the band.
