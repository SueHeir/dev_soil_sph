# SPHERIC Test 2 — saved pressure baseline (draft for review)

**Both physical cases fail.** This is a local diagnostic, not a scientific
pass or a solver run. From the worktree root, Python 3 standard library only:

```sh
python3 -B examples/bench_spheric_test2/pressure_audit/audit.py
python3 -B -m unittest discover -s examples/bench_spheric_test2/pressure_audit -p test_audit.py -v
```

The audit prints JSON to stdout. Exit 1 means unmet expectations (expected
here), 2 invalid input, 0 only that the audited subset meets expectations.
Tests should exit 0. No files are generated. Input hashes normalize CRLF to LF.
The test alone reads [saved scores](../plots/spheric_test2_results.csv) for
regression; the audit does not use them or import the original scorer.

## Control decision and recorded results

For zero gravity, at least one pressure check must fail and both health
checks must pass. Missing or nonfinite samples are invalid, not rejections.
The saved control fails all five pressure checks: `P1_nrmse`, `P1_arr`,
`P1_peak`, `P3_nrmse`, `roof_lt_front`. It passes `mass` and `rho_bound`.
Coarse and medium each pass only `P1_arr` and fail the other six checks.
Thus `expectation_met` is false, false, true in CLI order (exit 1).

Raw SHA-256 of the four audit inputs in this checkout:

```text
13dfed89987aabcc3c3b2022559d68667fe766402fd53a3b5fb86edc6a5716e4  marin_exp_data.csv
6efd51f7d084b82d849539230e2e1fb66908f5fe6c83f9a51eda924247f027b1  sim_coarse_dx050.csv
eddb811da9950e2190fb7b44f305ec398846f5bd8cc5818aa7b28b0c73d6d21d  sim_medium_dx037.csv
a5ede6d0bb39bdc27df76e0b6c2e467a3656664b9e198278dfe671415f818c45  sim_negctl_zerog.csv
```

Only MARIN contains CRLF. Its LF-normalized SHA-256 is
`2255b91e434a265825bf15d60f645a52d0d1ba3d2969d4b19b64a778437cf40f`.
The three simulation hashes match their JSON `sha256_lf` values directly.

## Inputs and interpretation

- [MARIN](../data/marin_exp_data.csv): supplied SPHERIC Test 2 v1.1 XLS
  extract per [benchmark provenance](../README.md), Kleefsman et al. (2005),
  DOI 10.1016/j.jcp.2004.12.007. The reference hash pins the supplied extract,
  not the original workbook. Peak-preserving subsampling is irregular.
- [Coarse](../data/sim_coarse_dx050.csv), [medium](../data/sim_medium_dx037.csv)
  and [zero gravity](../data/sim_negctl_zerog.csv) use the schedules in
  [coarse](../config_coarse.toml), [medium](../config_medium.toml) and
  [control](../config_negctl.toml) configs. Check each time against the first
  solver step at or after each 5 ms target, including endpoints. Both 6 s
  records have 1201 rows; control has 401 through 2 s. Maximum offset 0.2 ms.
- [Recorder](../main.rs): P1_Pa and P3_Pa are first and third pressure
  channels on the front face, (x,y)=(0.8245,0.4745) m, z=0.021 and 0.101 m
  respectively. No pressure swap follows from the H1/H3 erratum. Headers
  verify ordering, not physical wiring or particle interpolation.
- Follow [plot_results.py](../plot_results.py): interpolate linearly to
  inclusive 5 ms grids from zero; hold the first MARIN value at zero
  (first sample 0.000022 s). Raw means resampled, not native. Arrival is
  first raw P1 >500 Pa, tolerance 0.10 s. Filter the whole grid with five
  equal centered samples (20 ms span, zero padding), then take first maximum
  with center in [0,1.2) s. Null time means no positive peak. JSON peak
  pairs are [Pa, s]; peak time differences are simulation minus reference.
  P1 absolute relative peak error ≤35%; P3 peak descriptive only. Full-grid
  filtered RMSE / (1000 × 9.81 × 0.550 Pa) ≤0.25 per sensor. Full-record
  filtered P5–P8 maximum must be strictly below the positive P1 impact peak.
  Wave height and other benchmark findings remain outside this subset.

## Offline findings

Filtered peaks in kPa @ seconds; NRMSE dimensionless. MARIN P1 arrival 0.395 s.

| Trace | P1 arrival s | P1 peak | P3 peak | P1/P3 NRMSE |
|---|---:|---:|---:|---:|
| MARIN | 0.395 | 9.849 @ 0.415 | 6.283 @ 0.460 | — |
| Coarse | 0.430 | 15.861 @ 0.440 | 13.208 @ 0.440 | 0.6374 / 0.4177 |
| Medium | 0.425 | 16.734 @ 0.435 | 9.933 @ 0.435 | 0.3869 / 0.2824 |
| Zero gravity | none | 0 | 0 | 0.6399 / 0.5148 |

Arrivals meet tolerance, but P1 peaks exceed MARIN by 61.0% and 69.9%.
Both NRMSE checks and roof ordering fail in each run. The finite stationary
control is rejected as intended, not evidence of physical agreement.
Its errors use only 2 s. Invalid records cannot satisfy negative control.

Native global density extrema (kg/m³) are 10–1147.23 coarse and 10–1215.67
medium; maxima at 5.2552 and 5.985 s exceed the 1.05 ratio limit relative
to 1000 kg/m³. Control stays at 1000 with no mass drift. No sensor-local
density, intervening step extrema or complete fine trace is supplied;
the documented fine failure stands.

Absolute mass change relative to initial mass first exceeds 1e-6 at
0.3052 s coarse and 0.1101 s medium, before either simulated arrival.
At the first native sample at or after each filtered peak, drift is
0.145% coarse and 1.438% medium (both sensors peak together per run).
Maximum drift reaches 5.164% and 12.898% at 6 s. These are separate
observations: even the impact window is not a mass-conserving comparison.
Neither pressure nor density errors can be apportioned to drift from these
records. No trimming, retiming, calibration or threshold fitting was done.

Sampling, smoothing and CSV rounding limit timing and amplitude precision.
Instrument uncertainty, repeatability, raw workbook verification and an
independent holdout are unavailable. Treat these previously seen runs as
development evidence only. **After mass repair, rerun both resolutions and
the control**, keeping sensor definitions, schedules, reference and bands
fixed. Recheck conservation over the whole record and repeat this audit
on the new traces before interpreting changes. Preserve the old baseline
for comparison; regression tests describe these saved failures, not targets
for repaired physics. A fresh run against the same MARIN data is not a holdout.
