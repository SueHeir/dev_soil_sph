# SPHERIC Benchmark Test #2 — 3-D Dam-Break Wave Impact on a Box (`bench_spheric_test2`)

1:1 experimental benchmark replicating **K. M. T. Kleefsman, G. Fekken, A. E. P. Veldman, B. Iwanowski & B. Buchner (2005)**, *"A Volume-of-Fluid based simulation method for wave impact problems"*, *Journal of Computational Physics* **206**(1):363–393 ([DOI 10.1016/j.jcp.2004.12.007](https://doi.org/10.1016/j.jcp.2004.12.007)), codified as **SPHERIC Benchmark Test Case #2** (Issa & Violeau 2006, `test_case_2_v1p1.pdf`, MARIN experiments).

## Exact 1:1 Physical Setup (SPHERIC `test_case_2_v1p1.pdf`, Figs. 6–7)

- **Fluid:** Liquid water at 20 °C (`ρ_0 = 1000 kg/m³`, `μ = 1.002×10⁻³ Pa·s`, `γ = 7.0`, `g = 9.81 m/s²`), modeled with `soil_sph_constitutive::NewtonianFluidParams` (Tait EOS, Marrone et al. 2011 δ-SPH density diffusion `δ = 0.1`, Morris et al. 1997 laminar viscosity, and Adami et al. 2012 hydrostatic wall extrapolation).
- **Tank interior:** `3.220 m × 1.000 m × 1.000 m` (`x ∈ [0, 3.220]`, `y ∈ [0, 1.000]`, `z ∈ [0, 1.000]`, open roof), bounded by 3 layers of frozen Adami wall particles.
- **Initial water column:** `1.228 m × 1.000 m × 0.550 m` (`x ∈ [1.992, 3.220]`, `y ∈ [0, 1.000]`, `z ∈ [0, 0.550]`), initialized with the exact weakly-compressible Tait hydrostatic density/pressure profile (`hydrostatic_init = true`).
- **Box obstacle:** `0.161 m × 0.403 m × 0.161 m`, centered at `x = 0.744 m`, `y = 0.500 m` (`x ∈ [0.6635, 0.8245]`, `y ∈ [0.2985, 0.7015]`, `z ∈ [0, 0.161]`), filled with frozen boundary particles.
- **Wave height gauges (`H1–H4`)** along tank centerline `y = 0.500 m`, measured as column-integrated water depth `H_k = (Σ_{i ∈ col} m_i/ρ_i) / A_col` over a `3Δx × 3Δx` square column (matching MARIN's vertical resistance-wire gauges):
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

## Results

*(Populated after Mac fleet sweep.)*

![SPHERIC Test 2 wave heights H1-H4](plots/spheric_test2_wave_heights.png)

![SPHERIC Test 2 impact pressures P1-P8](plots/spheric_test2_pressures.png)
