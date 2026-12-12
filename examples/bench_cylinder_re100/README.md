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

## Results — resubmission (20 D periodic, filtered lift)

**Verdict: marginal PASS** under the protocol above. Bands untouched.

Gate-selection rule: the `h20` run on mini-1 (`Elizabeths-Mac-Mini`,
`arm64-Darwin`, 8 ranks) reached `t U/D = 72.0` (36 000 steps, wall
`5784 s` on a shared host), so it is the gate run. The `h20hpc` copy on
elizabeth-hpc left no `out_h20_hpc/` and its process was gone when the
output was collected; it is moot under the rule and is not scored. The
`d24h20` third point was never run (both Macs were full) and is
**WITHHELD**.

| Metric (window `t ∈ [35, 72]`) | `h20` **GATE** (`D/Δx = 16`) | `d12h20` (`D/Δx = 12`, reported) | Band / reference |
|---|---|---|---|
| Mean `C_D` (raw) | `1.637` (std `0.466`) | `1.640` (std `0.594`) | `[1.20, 1.65]`; ref `1.33–1.35` |
| St, mean crossings of low-passed `C_L` | `0.154` (5 cycles) | `0.168` (6 cycles) | `[0.145, 0.185]`; ref `0.165–0.177` |
| St, FFT peak of low-passed `C_L` (must agree within 10 %) | `0.162` (`5.2 %`) | `0.162` (`3.3 %`) | `Δf = 0.027` |
| Low-passed `C_L` rms / half peak-to-peak | `0.078` / `0.180` | `0.064` / `0.128` | rms `≥ 0.05`; amplitude ref `0.24–0.34` (not gated) |
| Raw `C_L` rms (for scale) | `0.451` | `0.627` | n/a |
| Open-buffer flux | spawned `368 640`, removed `368 367`, `N = 79 557` at end | — | `> 0` |
| Verdict | **PASS** | PASS | |

Read this pass with these caveats:

1. **The drag passes by less than its own sampling error.** `C_D = 1.637`
   is `0.013` under the band ceiling, while `std/√N = 0.466/√740 ≈ 0.017`
   even assuming independent samples. It is `+21 %` above Liu (1998) and
   `+23 %` above Calhoun (2002). Moving from 10 D to 20 D periodic height
   lowered it by only `0.031` (`1.668 → 1.637`).
2. **Drag shows no resolution trend.** `D/Δx = 12 → 16` changed `C_D` by
   `−0.003`, so the `~21 %` excess does not come down with refinement at
   this `Re_h` (≈ 8 at `D/Δx = 16`, ≈ 11 at 12). The `D/Δx = 24` point
   that would test this is WITHHELD.
3. **Strouhal sits low in the band.** The mean-crossing St (`0.154`) is
   `7 %` below Liu's `0.165`; the FFT peak (`0.162`) is `2 %` below. Five
   cycles in the window give about ±3 % resolution on St.
4. **Shedding amplitude is still about half the reference.** The low-passed
   lift amplitude `0.18` against `0.24–0.34` confirms the wake sheds at the
   right frequency but is under-resolved.
5. **The lift filter was chosen after the first run failed.** It was fixed
   and committed before any resubmission output was read, the cutoff
   (`St_c = 0.5`) sits well away from both the shedding band and the noise,
   and the FFT-agreement check guards against the filter producing the
   answer. It is still a protocol change made in response to a FAIL, and
   the raw-lift estimator on `h20` would have failed again (the driver's
   built-in verdict, which uses raw `C_L`, printed `St = 4.84`, FAIL; that
   is why `run.log` ends with `driver_exit=1`).
6. `run.log` also ends with a `WALL-CLOCK CAP 7300s REACHED` line. The run
   had already finished (`t = 72.0`, wall `5784 s`); the line comes from a
   replacement watchdog started at 16:08 UTC that the runner script did not
   track, so it fired after the driver had exited.

Artifacts: `out_h20/force_history.csv` and `out_h20/run.log` (gate run),
`out_d12_h20/` (second resolution point), `plots/cylinder_re100_results.csv`
(all scored cases, including the first-submission `d16` row) and
`plots/cylinder_re100_validation.png`, which now shows the `h20` gate run:
raw and low-passed lift, drag, and the `t = 72` wake. Wake snapshots are
not committed (~5 MB).

## Where this test is weak

- **Two resolutions, no convergence.** `D/Δx = 12` and `16` against
  Tafuni's `D/Δx = 100`; `C_D` is flat between them (`1.640 → 1.637`).
  Both `D/Δx = 24` runs are **WITHHELD**: `config_d24.toml` (10 D) ran at
  3.3 steps/s on a shared Mac (≈ 4.5 h for 54 000 steps) and was stopped
  at step 4 000; `config_d24_h20.toml` (20 D) never got a Mac slot.
  No convergence claim is made.
- **`Re_h ≈ 8`**: Tafuni note that `Re_h = U h/ν` should be ≲ 1 for a proper
  SPH outcome; they ran `Re_h ≈ 1.5` at Re = 100 and still saw forces
  overestimated at Re = 200 (`Re_h ≈ 3`). Expect C_D biased high here.
- **Periodic top/bottom** (20 D in the gate run, 10 D in the first
  submission) rather than Tafuni's 25 D tall domain: an infinite row of
  cylinders, which raises C_D and St relative to an isolated cylinder.
  Doubling the height lowered C_D by only 0.031, so confinement is not the
  main source of the excess drag.
- **Bands are wide.** `[1.20, 1.65]` is ±~20 % around the reference drag and
  the C_L check (`rms ≥ 0.05`) only tests that shedding exists, not its
  amplitude (references give amplitude 0.24–0.34, i.e. rms ≈ 0.17–0.24).
- Strouhal from upward mean crossings of `C_L(t)` (FFT cross-check reported);
  window `t ∈ [35, 72]` holds only ≈ 6 cycles, so St resolution is ≈ ±3 %.
- No independent MPI-invariance check on this case (the open-boundary MPI
  invariance gate is the Poiseuille bench).

## Run

```bash
# gate case + second resolution point (8 MPI ranks each; ~1.6 h each on an M-series Mac)
uv run --with matplotlib --with numpy --with scipy python3 examples/bench_cylinder_re100/sweep.py --cases h20,d12h20
# re-score and re-plot from the committed force histories
uv run --with matplotlib --with numpy --with scipy python3 examples/bench_cylinder_re100/sweep.py \
    --cases h20,d12h20,d24h20,h20hpc,d16 --analyze-only
# one capped run on a Mac (what produced out_h20/)
~/projects/fleet/bin/mac-run --pull examples/bench_cylinder_re100/out_h20 -- \
    'bash examples/bench_cylinder_re100/run_capped.sh examples/bench_cylinder_re100/config_h20.toml examples/bench_cylinder_re100/out_h20 8 6600'
```
