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
