# Floating box in regular waves: DualSPHysics `CaseFloatingWavesVal2` parity (`bench_dualsphysics_floating_box`)

Verdict: **FAIL** (honest). Heave matches the experiment closely at every resolution, but pitch amplitude,
surge drift, the still-water pitch control and one energy check miss their bands. The pitch error also
*grows* with refinement. Details and numbers below.

## What it tests

This is fluid–structure interaction between free-surface water and a freely floating rigid body. A
rectangular box (0.3 m long × 0.2 m high, relative density 0.5) floats in a 0.4 m deep flume. A piston
wavemaker generates regular waves with H = 0.10 m and T = 1.2 s. The box's surge, heave and pitch are
compared against the Ren, He, Dong & Wen (2015) experiment.

The geometry, wave and body parameters follow DualSPHysics v5 `examples/main/12_FloatingWaves/
CaseFloatingWavesVal2_Def.xml`. That case ships the experimental motion record that we commit as
`data/ren2015_exp_motion.csv` (106 samples, t = 1.91–8.98 s; columns `surge_exp`, `heave_exp`,
`roll_exp` from the case's `.ods`).

- **Reference (evidence tier: experiment):** B. Ren, M. He, P. Dong, H. Wen (2015). "Nonlinear simulations
  of wave-induced motions of a freely floating body using WCSPH method". *Applied Ocean Research*
  **50**:1–12. doi:10.1016/j.apor.2014.12.003. The record is the one DualSPHysics distributes with the case
  above. We did not have the paper PDF, so its own SPH-vs-experiment error figures are not quoted here.
- **Physics stack (no new physics in this example):** Tait WCSPH (`c0 = 20 m/s`, γ = 7), Wendland C2,
  Marrone δ-SPH (δ = 0.1), Morris laminar viscosity with μ = 1.002e-3 Pa s, and Adami et al. (2012) wall
  extrapolation including the moving-wall acceleration. `SphRigidBodyPlugin` (quaternion 6-DOF) integrates
  the floating box. The same plugin drives the piston as a kinematic body.
- **Benchmark-local systems in `main.rs`:**
  - `piston_drive`: Madsen (1971) 2nd-order piston law, i.e. DualSPHysics `<waveorder value="2">`.
  - `planar_constraint`: limits the box to surge, heave and pitch.
  - `sponge`: a velocity-damping zone from x = 5 to 7 m, used in place of DualSPHysics' 1:7 slope beach.
  - recorder: body motion, two wave gauges, and the mass and energy budget.
- **Quasi-2-D:** the flume is periodic in y with a width of 4 dx. Box mass and inertia are computed per slab
  width (fine case: M = 1.5 kg, Iyy = 0.01629 kg m², which is M(a²+b²)/12 for the solid box).

## Pass bands (`sweep.py`, fixed before the comparison metrics were computed)

All signals are compared over the experimental window 1.91–8.98 s (or the simulated part of it). The
experiment's surge origin is not the box's rest position (the record starts at surge = −0.10 m), so surge
is compared as displacement from the first record sample. Heave and pitch are compared demeaned.

| gate | band | rationale |
|---|---|---|
| heave amplitude A = √2·rms | ±20 % | Typical scatter between published WCSPH runs and this experiment |
| pitch amplitude | ±20 % | Same |
| heave / pitch phase (cross-correlation lag) | ≤ T/8 = 0.15 s | Phase within an eighth of a period |
| surge drift over the record | ±25 % | Second-order drift is harder to reproduce than first-order motion |
| fluid mass drift | ≤ 1e-12 relative | No particles may be lost or deleted |
| rigid-body distance error between two box particles | ≤ 1e-9 m | The quaternion integrator must stay rigid |
| energy: W_piston − (E_fluid + E_body + D_sponge) | ≥ −1 % of W at every sample | Dissipation must be non-negative, i.e. no spurious energy creation |
| still-water control: box surge, heave and pitch | < 5 % of the dx = 25 mm wave response | The response must come from the waves, not from settling noise |

These bands are engineering bands. They are not quoted from Ren et al. (2015).

## Measured (coarse, medium and still water on `macos-arm64-a` / `macos-arm64-b`, `aarch64-apple-darwin`; fine on `linux-x86_64`, `x86_64-linux`; regenerate with `python3 sweep.py --plot-only`)

| case | ranks | wall | heave A rel. err / lag | pitch A rel. err / lag | surge drift rel. err | min energy residual | verdict |
|---|---|---|---|---|---|---|---|
| coarse dx = 25 mm | 4 | 1286 s (macos-arm64-b) | −2.7 % / −0.03 s ✓ | **−30.9 %** ✗ / −0.05 s ✓ | **−30.5 %** ✗ | **−1.07 %** ✗ (t = 0.41 s) | FAIL |
| medium dx = 16.7 mm | 8 | 4183 s (macos-arm64-a) | −2.7 % / −0.02 s ✓ | **−37.8 %** ✗ / −0.02 s ✓ | −24.6 % ✓ | −0.98 % ✓ | FAIL |
| fine dx = 12.5 mm | 10 | 5940 s (linux-x86_64) | −3.8 % / −0.02 s ✓ | **−51.0 %** ✗ / −0.03 s ✓ | **−28.0 %** ✗ | −0.85 % ✓ | FAIL |
| still water dx = 25 mm | 2 | 2354 s (macos-arm64-a) | heave 4.2 % ✓, surge 3.5 % ✓ | **pitch 11.9 %** ✗ | | | FAIL |

In every case fluid mass is conserved exactly (particle count unchanged; the CSV prints the mass
to 11 significant digits) and the rigid-body error stays at round-off (≤ 3.9e-16 m). The incident wave
height at gauge 1 (x = 1.0 m) is 0.110 / 0.104 / 0.098 m at coarse / medium / fine, against a 0.10 m target. So wave
generation is not the source of the pitch deficit. About 39 % of the piston work goes into viscous and
numerical dissipation, and about 25 % is removed by the sponge.

![motion vs experiment](plots/motion_vs_experiment.png)
![energy budget](plots/energy_budget.png)

`data/summary.csv` holds every gate value from the last `sweep.py` run.

### Fine case

On the shared Macs (load about 53 on 12 cores) the fine case ran at only about 2 steps/s, so it was
stopped. It was re-run with the same config on `linux-x86_64` (`qsub -q sim`, 10 ranks), where all
55,556 steps took 5940 s, inside its 6600 s cap. The only difference is the output path. Its numbers
are x86_64; the other three cases are aarch64.

## Honest weaknesses

- **Pitch is underpredicted by 31 / 38 / 51 % at 25 / 16.7 / 12.5 mm. The error grows with refinement**,
  while heave stays within 4 % and the incident wave converges to H = 0.098 m. So the deficit is in the
  pitch-moment coupling, not in the waves, and it is not converging toward the experiment. Candidates, none of them tested here:
  - laminar viscosity plus δ-SPH, where DualSPHysics uses artificial viscosity α = 0.01;
  - the sponge versus the experiment's and DualSPHysics' sloped beach (reflections modulate pitch: see the
    beating in the pitch trace);
  - the box's real mass and inertia in Ren et al. (2015), which we did not have. We use DualSPHysics'
    `relativeweight = 0.5` with particle-derived inertia, and its `_inertia` block is commented out;
  - the 2-D box edges, which shed vortices that a 4-dx-wide periodic slab may resolve poorly;
  - a resolution-dependent bias in how the Adami wall pressure on the box's boundary particles is turned
    into torque. The growth with refinement makes this the first thing to check.
- **The still-water control is not quiet.** The box pitches up to ±2° from initial lattice settling and
  sloshing. That is 12 % of the wave-case pitch response, so pitch amplitudes carry a noise floor of
  that size.
- **The energy residual goes briefly negative (about −1 % of W) at t ≈ 0.4–0.5 s.** That is the initial
  pressure transient. Tait elastic (compression) energy is not counted in the budget, so this check is
  only approximate.
- **Isolated free-surface particles reach very low densities** (ρ_min = 10 kg/m³ at medium). There is no
  free-surface density correction.
- **The comparison is against one experimental realisation with no uncertainty band.** The reference
  surge origin is unknown, so absolute surge is not tested.
- **No DualSPHysics run was made**, so this is parity with the experiment, not code-to-code parity.

## Reproduce

    python3 examples/bench_dualsphysics_floating_box/gen_configs.py    # regenerate configs
    python3 examples/bench_dualsphysics_floating_box/sweep.py          # run all 4 cases + analyse (needs mpirun)
    python3 examples/bench_dualsphysics_floating_box/sweep.py --plot-only

## Harvest (candidates to promote; not moved in this PR)

`piston_drive` with `Madsen2` (a 2nd-order piston wavemaker on a kinematic `SphRigidBody`), `sponge`
(a damping zone with an energy tally) and `planar_constraint` (a DOF mask for rigid bodies) are reusable.
They are listed as `PROMOTE:` follow-ups in the PR report.
