# 2-D Re = 100 Circular Cylinder Wake Drag & Strouhal Shedding

Validates `soil_sph_physics::SphOpenBoundaryPlugin` (Tafuni et al. 2018 open
Inlet/Outlet buffers) coupled with Newtonian WCSPH (Tait EOS + Marrone δ-SPH +
Morris laminar viscosity + Adami no-slip walls) on 2-D flow past a circular
cylinder at $\text{Re} = U_\infty D / \nu = 100$.

## Setup

| Quantity | Value |
|---|---|
| Cylinder diameter $D$, free stream $U_\infty$ | `1.0 m`, `1.0 m/s` (`ρ_0 = 1`, `μ = 0.01` → Re = 100) |
| Sound speed / Mach | `c_0 = 10 m/s`, Ma = 0.1 |
| Resolution | `Δx = D/16 = 0.0625 m`, `h = 1.3 Δx` (`Re_h = U h/ν ≈ 8`) |
| Domain | inlet plane `x = -3.5 D`, outlet plane `x = 11.5 D`, 4-layer buffers each side; `z ∈ [-5D, 5D]` **periodic** (row of cylinders 10 D apart); one-particle-thick periodic `y` slab |
| Inlet buffer | Dirichlet `u = (U_∞, 0)`, pressure extrapolated from ghost nodes (1st-order MLS), dynamic spawning |
| Outlet buffer | velocity extrapolated (zero-gradient), pressure prescribed `p = p_bg`, particle removal |
| Run | `dt = 2e-3 s`, 36 000 steps (`t U/D = 72`), averages over `t ≥ 35` |
| Forces | sum of `atoms.force` on the cylinder boundary particles, sampled in `PostForce` before `sph_freeze`; `C = F / (½ ρ U² D Δy)` |

## Primary references

- Tafuni, Domínguez, Vacondio & Crespo (2018), *CMAME* **342**:604–624,
  DOI 10.1016/j.cma.2018.08.004, §4.1 (accepted manuscript, Univ. Parma
  repository). Their domain is 20 D × 25 D at `Δx = D/100`, `h = 1.5 Δx`.
  - **Table 1** (Strouhal, Re = 100): SPH present `0.177`; Liu et al. (1998)
    `0.165`; Calhoun (2002) `0.175`; Marrone et al. (2013) `0.168`; Vacondio
    et al. (2013) `0.175`.
  - **Table 2** (lift amplitude C_L, Re = 100): SPH present `0.322`; Liu
    `0.339`; Calhoun `0.298`; Marrone `0.240`; Vacondio `0.330`.
  - The text gives C_D only for Re = 20 (`2.29`) and Re = 200 (`1.46`); the
    Re = 100 drag appears only graphically (Fig. 9). **An earlier version of
    this README quoted "C_D ≈ 1.44–1.46" from Tafuni for Re = 100; that was a
    misattribution and has been removed.**
- Re = 100 mean drag from the body-fitted / Cartesian-grid references Tafuni
  compares against: Liu, Zheng & Sung (1998) `C_D = 1.35 ± 0.012`, Calhoun
  (2002) `C_D = 1.330 ± 0.014`. Taken from the comparison tables in
  arXiv:2010.01702 and arXiv:2206.06495 (secondary tabulations; the
  primary papers were not read for this benchmark).

## A priori pass bands (unchanged from the original driver; not refitted)

- Time-averaged drag $C_D \in [1.20, 1.65]$ — reference `1.33–1.35` with
  allowance for the confinement of a 10 D periodic row (blockage raises drag)
  and coarse resolution.
- Strouhal $\text{St} \in [0.145, 0.185]$ — reference spread `0.165–0.177`.
- Sustained shedding: $C_{L,\text{rms}} \ge 0.05$, ≥ 3 cycles in the window,
  and open buffers actually spawned and removed particles.

## Results — first submission (10 D periodic, raw lift)

**Verdict: FAIL** (`D/Δx = 16`, 4 MPI ranks, `Elizabeths-Mac-Mini-2`,
`aarch64-apple-darwin`, `rustc 1.100.1`, 2026-12-09, wall 3122 s on a shared
host). The bands were not touched.

| Metric (window `t ∈ [35, 72]`) | Measured | Band / reference | Check |
|---|---|---|---|
| Mean `C_D` | `1.668` (std `0.484`) | `[1.20, 1.65]`; ref `1.33–1.35` | **FAIL** (`+24 %` vs Liu) |
| St, a priori mean-crossing estimator | `4.453` (163 "cycles") | `[0.145, 0.185]` | **FAIL** |
| St, global FFT peak of `C_L` | `4.885` | n/a | noise peak |
| St, FFT peak restricted to `0.05 < St < 0.5` *(diagnostic, post hoc, not a gate)* | `0.162` (amplitude `0.089`, bin `Δf = 0.027`) | ref `0.165–0.177`; amplitude ref `0.24–0.34` | not scored |
| `C_L` rms | `0.519` | `≥ 0.05` | passes, but is noise |
| Open-buffer flux | spawned `184 320`, removed `184 378`, `N` = `39 546` at end | `> 0` | PASS |

What the evidence shows:

1. **The open buffers work as plumbing.** They carry 184 k particles through
   the domain over `t U/D = 72` with particle count steady to 0.15 %, and the
   wake snapshot (`plots/cylinder_re100_validation.png`) shows a meandering
   von Kármán wake with wavelength ≈ 5–6 D, consistent with a shedding
   frequency near St ≈ 0.16.
2. **The cylinder force signal is dominated by high-frequency noise.**
   `C_L` has rms `0.52` with its spectral peaks at St ≈ 2.8–4.9. That is far
   above the shedding band and most likely the WCSPH acoustic/pressure noise
   seen by the boundary particles (c_0 = 10 U, sampled every 25 steps =
   0.05 D/U). The mean-crossing St estimator counts this noise. The true
   shedding peak (0.162) is present but its amplitude (0.089) is about 3×
   below the references, so shedding is under-resolved at
   `Re_h ≈ 8`.
3. **Drag is 24 % high**, in the direction expected from `Re_h ≈ 8`
   (Tafuni: forces overestimated already at `Re_h ≈ 3`) and from the 10 D
   periodic confinement. Sub-window means are stable (`1.651` on `[35, 50)`,
   `1.679` on `[50, 72]`), so the miss is not sampling noise: std/√N =
   `0.484/√740 ≈ 0.018` assuming independent samples.

What would need to change to pass, as future work rather than done here:
`D/Δx ≥ 32` (or a smaller `h` / larger ν ratio to get `Re_h ≲ 2`), a taller
domain, and a force measurement that is robust to acoustic noise (e.g.
control-volume momentum or a low-pass filter fixed *before* the run). Picking
the band-limited peak after seeing this run would be post hoc, so it is
reported as a diagnostic only.

Artifacts: `plots/cylinder_re100_results.csv`, `plots/cylinder_re100_validation.png`,
`out/force_history.csv` (raw `C_D`, `C_L` every 0.05 D/U; the per-rank wake
snapshots are not committed, 2.5 MB).

## Resubmission protocol (declared before any resubmission run)

Committed in `e24d3f3` / `1c4709a` (author dates 2026-12-09 08:30 / 08:42
UTC; hashes after the rebase on `main`), and in `sweep.py`, before any
resubmission output was read (the `d12h20` run started 08:33 UTC). Bands are **unchanged**.

- **Gate case `h20`** (`config_h20.toml`): `D/Δx = 16`, periodic height
  **20 D** (blockage 5 %) instead of 10 D; otherwise identical to
  `config.toml`, 8 ranks, `t U/D = 72`.
- **Second resolution point `d12h20`** (`config_d12_h20.toml`): `D/Δx = 12`,
  20 D, `dt` scaled by 16/12. Scored against the same bands and reported;
  not part of the verdict.
- **Third resolution point `d24h20`** (`config_d24_h20.toml`): `D/Δx = 24`,
  20 D, 12 ranks; reported only (declared at 08:45 UTC, after the other two
  launched but before any of their output was read).
- **Force measure.** `C_D` = arithmetic mean of the raw boundary-particle
  drag over `t ≥ 35` (a linear filter cannot change a mean). `C_L` is
  low-passed with a zero-phase 4th-order Butterworth (`scipy.signal.butter`
  + `filtfilt`) at `St_c = 0.5`, ~3× above the shedding band and ~6× below
  the St ≈ 3–5 acoustic noise of the first run, before the unchanged
  upward-mean-crossing St estimator. The FFT peak of the filtered `C_L`
  must agree with that St within 10 %. Shedding requires filtered
  `C_L,rms ≥ 0.05` and ≥ 3 cycles.

@@RESUB_RESULTS@@

## Where this test is weak

- **Single resolution.** `D/Δx = 16` against Tafuni's `D/Δx = 100`. The
  `config_d24.toml` companion (`D/Δx = 24`, 8 ranks) ran at 3.3 steps/s on a
  shared `Elizabeths-Mac-Mini`, i.e. ≈ 4.5 h for the 54 000 steps; it was
  stopped at step 4 000 and is **WITHHELD**. No convergence claim is made.
- **`Re_h ≈ 8`**: Tafuni note that `Re_h = U h/ν` should be ≲ 1 for a proper
  SPH outcome; they ran `Re_h ≈ 1.5` at Re = 100 and still saw forces
  overestimated at Re = 200 (`Re_h ≈ 3`). Expect C_D biased high here.
- **Periodic top/bottom at 10 D** rather than Tafuni's 25 D tall domain: an
  infinite row of cylinders, which raises C_D and St relative to an isolated
  cylinder. The band absorbs this but it is not separated out.
- **Bands are wide.** `[1.20, 1.65]` is ±~20 % around the reference drag and
  the C_L check (`rms ≥ 0.05`) only tests that shedding exists, not its
  amplitude (references give amplitude 0.24–0.34, i.e. rms ≈ 0.17–0.24).
- Strouhal from upward mean crossings of `C_L(t)` (FFT cross-check reported);
  window `t ∈ [35, 72]` holds only ≈ 6 cycles, so St resolution is ≈ ±3 %.
- No independent MPI-invariance check on this case (the open-boundary MPI
  invariance gate is the Poiseuille bench).

## Run

```bash
# full run (needs mpirun for the 4-rank layout; serial fallback otherwise)
uv run --with matplotlib --with numpy python3 examples/bench_cylinder_re100/sweep.py --cases d16
# re-plot from an existing out/force_history.csv
uv run --with matplotlib --with numpy python3 examples/bench_cylinder_re100/sweep.py --cases d16 --analyze-only
```
