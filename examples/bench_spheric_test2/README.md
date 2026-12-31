# SPHERIC Benchmark Test #2 — 3-D Dam-Break Wave Impact on a Box (`bench_spheric_test2`)

1:1 experimental benchmark replicating **K. M. T. Kleefsman, G. Fekken, A. E. P. Veldman, B. Iwanowski & B. Buchner (2005)**, *"A Volume-of-Fluid based simulation method for wave impact problems"*, *Journal of Computational Physics* **206**(1):363–393 ([DOI 10.1016/j.jcp.2004.12.007](https://doi.org/10.1016/j.jcp.2004.12.007)), codified as **SPHERIC Benchmark Test Case #2** (Issa & Violeau 2006, `test_case_2_v1p1.pdf`, MARIN experiments).

## Exact 1:1 Physical Setup (SPHERIC `test_case_2_v1p1.pdf`, Figs. 6–7)

- **Fluid:** Liquid water at 20 °C (`ρ_0 = 1000 kg/m³`, `μ = 1.002×10⁻³ Pa·s`, `γ = 7.0`, `c_0 = 35.0 m/s`, `g = 9.81 m/s²`), modeled with `soil_sph_constitutive::NewtonianFluidParams` (Tait EOS, interior Marrone et al. 2011 δ-SPH density diffusion `δ = 0.1`, Morris et al. 1997 laminar viscosity, and Adami et al. 2012 hydrostatic wall extrapolation; free-slip walls).
- **Tank interior:** `3.220 m × 1.000 m × 1.000 m` (`x ∈ [0, 3.220]`, `y ∈ [0, 1.000]`, `z ∈ [0, 1.000]`, open roof), bounded by 3 layers of frozen Adami wall particles.
- **Initial water column:** `1.228 m × 1.000 m × 0.550 m` (`x ∈ [1.992, 3.220]`, `y ∈ [0, 1.000]`, `z ∈ [0, 0.550]`, flush to `x = 3.220`), initialized with the exact weakly-compressible Tait hydrostatic density/pressure profile (`hydrostatic_init = true`).
- **Box obstacle:** `0.161 m × 0.403 m × 0.161 m`, centered at `x = 0.744 m`, `y = 0.500 m` (`x ∈ [0.6635, 0.8245]`, `y ∈ [0.2985, 0.7015]`, `z ∈ [0, 0.161]`), filled with frozen boundary particles.
- **Wave height gauges (`H1–H4`)** along tank centerline `y = 0.500 m`, measured as column-integrated water depth `H_k = (Σ_{i ∈ col} V_0) / A_col` over a `3Δx × 3Δx` square column using conserved reference particle volume `V_0 = Δx³` (matching MARIN's vertical resistance-wire gauges):
  - `H1`: `x = 0.496 m` (behind the box)
  - `H2`: `x = 0.992 m` (just in front of the box)
  - `H3`: `x = 1.488 m` (between box and gate)
  - `H4`: `x = 2.638 m` (inside the reservoir, initial height `0.550 m`)
- **Impact pressure sensors (`P1–P8`)** on the box at `y = 0.4745 m` (`0.176 m` from the `y = 0.2985 m` box side, SPHERIC Fig. 7), measured via Shepard-normalized 3D Wendland C2 interpolation with Adami hydrostatic correction:
  - Front face (`x = 0.8245 m`): `P1..P4` at `z = 0.021, 0.061, 0.101, 0.141 m`
  - Top face / roof (`z = 0.161 m`): `P5..P8` at `x = 0.8035, 0.7635, 0.7235, 0.6835 m`
- **Duration:** `t ∈ [0, 6.0] s`, sampled at `200 Hz` (`Δt_sample = 5 ms`).

### Reference Data Provenance (`data/marin_exp_data.csv`)

Extracted directly from the official SPHERIC Test 2 archive (`SPHERIC_Test2.zip` → `test_case_2_exp_data.xls`, `Experimental_data` sheet, 7,395 samples at ~1 kHz) subsampled to 5 ms while preserving exact peak rows for all 12 channels.

> **Known SPHERIC Test 2 erratum:** In the raw `test_case_2_exp_data.xls` spreadsheet, columns `H1 (m)` and `H3 (m)` are swapped relative to Kleefsman (2005) Fig. 1 and SPHERIC `test_case_2_v1p1.pdf` Fig. 6 (raw `H1` rises at `t = 0.250 s`, immediately downstream of the gate at `x = 1.488 m`, whereas raw `H3` remains dry until `t = 0.933 s`, behind the box at `x = 0.496 m`). `data/marin_exp_data.csv` maps `H1` and `H3` to their true physical Kleefsman Fig. 1 / SPHERIC Fig. 6 coordinates.

## A Priori Pass Bands (Independent Literature Criteria)

- **Wave heights `H1–H4`:** `NRMSE = RMSE / H_0 ≤ 0.12` for `H2, H3, H4` (`≤ 0.15` for wake gauge `H1`); wave arrival times at `H2` and `H3` (`H > 0.05 m`) within `±0.10 s` of MARIN (`0.406 s` and `0.250 s`).
- **Front-face impact pressures `P1–P4`:** `P1` impact arrival (`P1 > 500 Pa`) within `±0.10 s` of MARIN (`0.395 s`); 20 ms boxcar-filtered first-impact peak (`t < 1.2 s`) at `P1` within `±35%` of MARIN (`9.85 kPa`); `P1` and `P3` full-record NRMSE normalized by `ρ_0 g H_0 = 5395.5 Pa` `≤ 0.25`.
- **Roof pressures `P5–P8`:** Peak roof pressure strictly below front-face `P1` peak.
- **Conservation & health:** Mass relative drift `≤ 10⁻⁶`, weak-compressibility `ρ_max / ρ_0 ≤ 1.05`, strict finiteness.
- **Falsifiability negative control (`config_negctl.toml`):** Identical setup with `g_z = 0.0` (`[validation] expect = "reject"`); passes iff the exact same validation oracle rejects the stationary zero-g run.

## Running the Benchmark

```bash
# Single resolution (MPI)
cargo build --release --features mpi_backend --example bench_spheric_test2
mpirun -np 4 ./target/release/examples/bench_spheric_test2 \
    examples/bench_spheric_test2/config_coarse.toml

# Full resolution ladder + negative control + plots
python3 examples/bench_spheric_test2/sweep.py

# Regenerate plots and verdicts from committed data/*.csv
python3 examples/bench_spheric_test2/sweep.py --plot-only
```

## Results (`macos-arm64-a` & `macos-arm64-b`, `aarch64-apple-darwin`)

**Overall verdict: HONEST FAIL** — Free-surface wave heights (`H1–H4`) and arrival timings (`H2`, `H3`, `P1`) **PASS** on both completed resolutions (with `H4` NRMSE converging from `8.2%` to `4.4%`), and the zero-g negative control **PASSES by rejection**, while impact pressures (`P1–P8`), weak-compressibility density bounds, mass conservation, and fine-resolution late-time stability **FAIL** due to unstabilized `Re ~ 10⁶` violent impact without Monaghan artificial viscosity (`AV = 0`) or short-range wall non-penetration repulsion in `soil_sph_physics`'s `Newtonian` branch.

| Case | Resolution / MPI / Host (`arm64`) | Wall | `H1, H2, H3, H4` NRMSE (band `≤0.15, 0.12×3`) | `P1` arr. (`0.395±0.10 s`) | `P1` 20 ms peak (`9.85±35% kPa`) | `P1, P3` NRMSE (`≤0.25`) | `ρ_max/ρ_0` (`≤1.05`) | Mass drift (`≤1e-6`) | Verdict |
|---|---|---:|---|---:|---:|---|---:|---:|---|
| `coarse_dx050` | `Δx=50 mm`, 5,500 fluid, 4 ranks (`macos-arm64-b`) | `413 s` | `0.098, 0.065, 0.067, 0.082` ✓ | `0.430 s` ✓ | `15.86 kPa` ✗ | `0.637, 0.418` ✗ | `1.147` ✗ | `5.16%` ✗ | **FAIL** |
| `medium_dx037` | `Δx=36.7 mm`, 13,770 fluid, 6 ranks (`macos-arm64-b`) | `892 s` | `0.114, 0.069, 0.062, 0.044` ✓ | `0.425 s` ✓ | `16.73 kPa` ✗ | `0.387, 0.282` ✗ | `1.216` ✗ | `12.90%` ✗ | **FAIL** |
| `fine_dx028` | `Δx=27.5 mm`, 32,400 fluid, 6 ranks (`macos-arm64-a`) | `1540 s` | ran to `t=3.94 s` (step 17,900/27,273), `Ke: 807→407 J` | — | — | — | `1.152` (at 3.5 s) | `2.3%` (at 3.6 s) | **FAIL** (panic at `t=3.94 s`) |
| `negctl_zerog` | `Δx=50 mm`, `g_z=0`, 4 ranks (`macos-arm64-a`) | `159 s` | `0.387, 0.347, 0.229, 0.506` | none | `0.00 kPa` | `0.640, 0.515` | `1.000` | `0.00%` | **PASS (rejected)** |

### Root-Cause Analysis of Honest FAILs

1. **Acoustic pressure ringing & kinetic-energy growth (`AV = 0` at `Re ~ 10⁶`):** `soil_sph_physics`'s `ConstitutiveModel::Newtonian` path applies interior Marrone δ-SPH (`δ = 0.1`, gated on `det(B_i) > 0.75`) and Morris laminar viscosity (`μ = 1.002×10⁻³ Pa·s`), with **zero Monaghan artificial viscosity** (`AV_ALPHA = 0`). At `Δx = 28–50 mm`, the physical cell Reynolds number is `Re_Δx ~ 10⁵`, so Morris viscosity dissipates negligible energy; acoustic waves from violent slamming (`c_0 = 35 m/s`) ring at `±5–10 kPa` on `P1–P8` and drive `P1` 20 ms peak overshoot (`15.9–16.7 kPa` vs `9.85 kPa`). Refining `Δx = 50 → 37 mm` cuts `P1/P3` NRMSE substantially (`0.637/0.418 → 0.387/0.282`), but does not eliminate the ringing.
2. **Wall-leakage mass drift (`5.2–12.9%`):** Unlike `Granular`, the `Newtonian` momentum path omits short-range non-penetration wall repulsion (`f_n_rep` for `r < 0.769 h`). Under violent free-surface impact where `p_f` clamps to `0` on rarefied particles, Adami wall pressure vanishes (`p_w = 0` on vertical walls) and fast particles penetrate the 3-layer wall and exit the fixed domain.
3. **Fine-resolution `t = 3.94 s` blowup (`fine_dx028`):** Rarefied free-surface splash particles reach the continuity positivity floor (`ρ_min = 0.01 ρ_0 = 10 kg/m³`); upon re-impacting the returning bore without artificial viscosity, `p/ρ²` amplifies by `10⁴×`, ejecting two particles across more than one MPI subdomain in a single `2.2×10⁻⁴ s` step (`soil_core::comm::exchange` panic on rank 3).

![SPHERIC Test 2 wave heights H1-H4](plots/spheric_test2_wave_heights.png)

![SPHERIC Test 2 impact pressures P1-P8](plots/spheric_test2_pressures.png)
