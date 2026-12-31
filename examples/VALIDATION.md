# dev_soil_sph Scientific Validation

This ledger tracks the checked-in, skeptic-facing scientific validation gates
for `dev_soil_sph` (granular μ(I) + kinetic-theory SPH on `soil`/`grass`). Every
validation gate compares against an **independent external reference** — an
experiment, an analytical criterion, or a different continuum/DEM code — with a
**numeric pass/fail band quoted from the cited paper** (not back-fitted to
`dev_soil_sph`'s own output) and exits non-zero on failure. No pass band is
widened to turn a shortfall green.

Numerical and parallel verification checks (`rest_state` equilibrium,
`column_collapse` 1/2/4-rank MPI invariance, and constitutive ODE convergence)
live in [`VERIFICATION.md`](VERIFICATION.md).

Run the validation harness via [`ci_validation.py`](ci_validation.py):

```bash
python3 examples/ci_validation.py --suite smoke   # green no-MPI gates
python3 examples/ci_validation.py --suite full    # all green gates incl. MPI invariance
python3 examples/ci_validation.py --suite all     # includes honest-FAIL column_collapse sweep
```

**Latest full verification:** `2026-12-07` on `macos-arm64-b`
(`aarch64-apple-darwin`, `arm64`, `rustc 1.100.1`), `cargo test --release --workspace`
(33 unit tests passed; 1 doc-test passed, 1 doc-test ignored in `soil_sph_core`),
`cargo clippy --workspace --all-targets -- -D warnings` (PASS),
`RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` (PASS), and full
validation sweep (**5/6 gates PASS, 1/6 honest FAIL**).

**Stress and soil update:** 2026-12-25, `x86_64` Linux, soil `70cf05f`. All granular
gates below were re-run after the stress-rotation and kinetic-theory fixes; see the
[log](#stack-revalidation-log) for previous values. The fluid benchmarks
(`bench_spheric_test2`, `bench_dualsphysics_floating_box`) were not re-run.

**Granular wall update:** 2026-12-26, `x86_64` Linux. Granular walls now carry their own
μ(I) stress ([log](#stack-revalidation-log)). All granular gates below were re-run at
shipped settings. "Was" gives the 2026-12-25 values.

---

## Summary Ledger

| Gate | Example(s) | Evidence tier | Pass band | Measured | Verdict |
|---|---|---|---|---|---|
| Hydrostatic column & tensile stability | [`hydrostatic_column`](hydrostatic_column/README.md) | Analytical hydrostatic balance + literature stability criterion (Bui et al. 2008) | `dp/dz / (-ρg) ∈ [0.7, 1.3]` (regression floor `≥ 0.9800`), `p_min ≥ -0.5% · ρgH` (`-3.31 Pa`), density spread `< 2%` | ratio `0.9957` (`-14651.2` vs `-14715.0 Pa/m`; was `0.9896`), `p_min = +43.81 Pa`, density spread `0.018%` | **PASS**, weak evidence (see §1) |
| μ(I) return-map recovery | [`simple_shear_mu_i`](simple_shear_mu_i/README.md) | Empirical flow law (Jop, Forterre & Pouliquen 2006; GDR MiDi 2004) | `(μ_s, μ_2, I_0)` within 2% of `(0.380, 0.640, 0.280)`, max residual `≤ 5e-3`, RMS `≤ 2e-3`, I-collapse `≤ 5e-3` | `(0.38001, 0.63985, 0.28042)`, max `1.87e-4`, RMS `5.17e-6`, I-collapse `1.62e-3` (all 6 checks PASS) | **PASS** |
| Footpad bearing/sinkage | [`footpad`](footpad/README.md) | Empirical law + cross-code DEM (Bekker 1956/1969; Wong 2008; DIRT DEM) | `n ∈ [0.824, 1.600]`, `R² ≥ 0.90`, rise `≥ 500 Pa`, monotone (`≤ 2%` drop), zero-g rejected | `n = 0.921` (was `0.970`), `R² = 0.978`, rise `1166.5 Pa` (86 samples), zero-g rejected (`n = 0.751`, `R² = 0.392`, `72.7 Pa`) | **PASS**, weak evidence (see §3) |
| Lube et al. (2005) 1:1 granular collapse | [`bench_lube2005_granular_collapse`](bench_lube2005_granular_collapse/README.md) | Experimental paper replication (Lube et al. 2005, *PRE* **72**:041301, coarse quartz sand, `L_0 = 4.8 cm`) | Runout (Eqs. 3–4), height (Eqs. 6–7), duration `3.3 a^{1/2} ± 25%` (Eq. 17), `A_n ∈ [0.30, 0.44]` for `a > 2.8` (Eq. 11), plus `negctl` | `a=1.5, 2.0, 3.0, 5.0`, `negctl` **PASS** (5/8); `a=0.5` runout `0.375 < 0.510` **FAIL** (was `0.458`); `a=1.0` runout `0.958 < 1.020` **FAIL** (was `1.125` PASS); `a=7.0` `t_∞ = 6.433 < 6.548` **FAIL** on 2 ranks (was `6.505`); `negctl` rejected in 16 of 16 seeds; `a=0.5` resolution ladder `Δx = 4/3/2 mm` runout `0.375/0.469/0.521`: 12-layer rung **PASS**, not converged | **FAIL** |
| Column collapse aspect sweep | [`column_collapse`](column_collapse/README.md) | Experimental envelope (Lube et al. 2005; Lajeunesse et al. 2005; LSP 2011 Eqs. 3.1–3.2) | Lube/Lajeunesse run-out & LSP height bands across `a = 0.5, 1, 2, 3, 6`, `a=2` `config_a/b/c`, plus `negctl` | `a=2` (`config_c`, and `config_b` `2.90` with its set-up corrected, was `2.10` FAIL), `a=6` (`7.50`, was `7.90` FAIL), `negctl` **PASS**; run-out below the band **FAIL**: `a=0.5` `0.58 < 0.60` (was `0.73` PASS), `a=1` `1.15 < 1.20` (was `1.35`; height `0.72 < 0.75` too), `a=2` `config_a` `2.30 < 2.40` (was `2.50` PASS), `a=3` `3.90 < 3.95` (was `4.10` PASS) | **FAIL** |
| SPHERIC Test #2 3-D dam break on a box | [`bench_spheric_test2`](bench_spheric_test2/README.md) | Experimental benchmark (Kleefsman et al. 2005, *JCP* **206**:363–393; MARIN / SPHERIC Test 2) | `H1..H4` NRMSE `≤ 0.15/0.12×3`, `H2/H3/P1` arrival `±0.10 s`, `P1` 20 ms peak `9.85±35% kPa`, `P1/P3` NRMSE `≤ 0.25`, `ρ_max/ρ_0 ≤ 1.05`, mass drift `≤ 1e-6`, plus `negctl` | `H1..H4` NRMSE (`0.114/0.069/0.062/0.044` at `37 mm`), all arrivals, and `negctl` **PASS**; `P1/P3` ringing (`0.387/0.282`), `ρ_max=1.22`, mass drift `5.2–12.9%`, `fine` panic at `t=3.94 s` **FAIL** | **FAIL** |

See [`VERIFICATION.md`](VERIFICATION.md) for the paired `rest_state` equilibrium
gate (`4.735e-15 m/s`) and the `column_collapse` MPI 1/2/4-rank invariance gate
(every field within `1.2e-24` at step 4000, final profile `0.000e+00 m`).

---

## 1. Hydrostatic Column & Tensile Stability (`hydrostatic_column`)

**Example & config:** `hydrostatic_column` (`examples/hydrostatic_column/config.toml`).
**Evidence tier:** Analytical hydrostatic balance (`dp/dz = −ρg`) + Bui,
Fukagawa, Sako & Ohno (2008), *IJNAMG* **32**:1537,
DOI [10.1002/nag.688](https://doi.org/10.1002/nag.688) tensile-instability
criterion.

Bui et al. document the failure mode every SPH-soil code must survive: the
**SPH tensile instability**, which results in unrealistic fracture and particle
clustering under tension. A column of granular material settled under gravity is
a clean probe: the physical answer is compressive and smooth, so any spurious
tension or clumping is a numerical artifact.

| Check | Criterion | Measured |
|---|---|---|
| Hydrostatic gradient | `dp/dz` in `[0.7, 1.3] × (−ρg)` | ratio `0.9957` (`-14651.2` vs `-14715.0 Pa/m`) ✓ |
| Hydrostatic gradient regression floor | ratio `≥ 0.9800` (target `1.0`; raised from `0.8208`) | ratio `0.9957` ✓ |
| **No tensile instability** (Bui 2008) | `p_min ≥ −0.5% · ρgH` (`-3.31 Pa`, compressive everywhere) | `p_min = +43.81 Pa` (`p ∈ [43.81, 704.65] Pa`) ✓ |
| **No clumping / voids** (Bui 2008) | density spread `(ρ_max − ρ_min)/ρ < 2%` | `0.018%` ✓ |

The broad `[0.7, 1.3]` hydrostatic band is the external-reference validation
window; the tightened `0.9800` ratchet floor (raised from `0.8208` prior to
Adami boundary extrapolation and interior Marrone δ-SPH) guards against
numerical regression and should only move upward toward `1.0`. Because pressure
stays strictly positive (`+43.81 Pa` to `+704.65 Pa`) and density is tight to
`0.018%`, the Wendland C2 kernel/EOS combination does not trip tensile
instability here without artificial stress.

![hydrostatic column validation](hydrostatic_column/plots/hydrostatic_column_validation.svg)

Regenerated by `python3 examples/hydrostatic_column/sweep.py` (see also the
combined rest-state/hydrostatic figure in [`VERIFICATION.md`](VERIFICATION.md)).

**The gradient check is weak evidence.** The column starts at uniform density, bounces, and is
read once, at step 4000, before it has settled. With the present walls the same run gives
`0.77` at step 3900, `0.996` at 4000, `0.48` at 4100 and `1.14` at 4200. Before the granular
wall update it gave `0.99` at step 4000 and `0.58` at 4100. The ratio therefore says little
about the walls, and the `0.9800` floor cannot detect a small regression. A settled column need
not give `1.0` either: the pressure alone gave `0.85` before the update, because the bed also
carries a vertical deviatoric stress, and the total vertical stress gave `1.02`.

**A bed started out of balance now rings longer.** The rms vertical speed of this column at
0.6 s is `0.45 mm/s`; before the granular wall update it was `0.004 mm/s`. Beds started with
`hydrostatic_init = true` ring much less, but they do ring: the peak speed in a flat 50 mm bed is
still `0.06` to `0.3 mm/s` between 0.3 and 0.6 s. Beds settled with damping do not show this.

**Honest weakness:** Besides the points above, this uses a regular lattice and does not test
dynamic free-surface flow or large plastic shear.

---

## 2. Simple Shear μ(I) Return Map (`simple_shear_mu_i`)

**Example:** `simple_shear_mu_i` (self-contained; target constants baked in, no
config file).
**Evidence tier:** Empirical constitutive-law recovery against Jop, Forterre &
Pouliquen (2006), *Nature* **441**:727,
DOI [10.1038/nature04801](https://doi.org/10.1038/nature04801), and GDR MiDi
(2004), *EPJE* **14**:341,
DOI [10.1140/epje/i2003-10153-0](https://doi.org/10.1140/epje/i2003-10153-0).

The example sweeps inertial number `I`, fits
`μ(I) = μ_s + (μ_2 − μ_s)·I/(I + I_0)` to the measured return-map stress ratios,
and compares the fit against the cited glass-bead constants `(0.380, 0.640, 0.280)`.

| Check | Criterion | Measured |
|---|---|---|
| Fitted constants | `(μ_s, μ_2, I_0)` within 2% of `(0.380, 0.640, 0.280)` | `(0.38001, 0.63985, 0.28042)` ✓ |
| Point residuals | max `|μ_measured − μ_target| ≤ 5×10⁻³` | `1.87×10⁻⁴` ✓ |
| Fit residual | RMS `≤ 2×10⁻³` | `5.17×10⁻⁶` ✓ |
| I-collapse | same `I` at different pressure agrees within `5×10⁻³` | `1.62×10⁻³` ✓ |

![mu(I) return-map recovery](simple_shear_mu_i/plots/mu_i_recovery.png)

Regenerated by `python3 examples/simple_shear_mu_i/sweep.py`.

**Honest weakness:** This exercises `soil_sph_constitutive` in isolation (no SPH
spatial operators or boundary interactions).

---

## 3. Footpad Bearing/Sinkage (`footpad`)

**Example & configs:** `footpad` (`examples/footpad/config.toml`,
`examples/footpad/config_negctl.toml`).
**Evidence tier:** Empirical Bekker (1956, 1969) / Wong (2008) pressure-sinkage
terramechanics law `p = (k_c / b + k_φ) z^n`, cross-checked against DIRT's
independent DEM plate-sinkage benchmark (`examples/bench_plate_sinkage`,
committed reference in `examples/footpad/data/dirt_bekker_reference.csv`,
exponent range `n ∈ [1.074, 1.484]` expanded by `0.25` and clipped to the
granular-soil Bekker band `[0.4, 1.6]`, yielding gate `[0.824, 1.600]`).

The Rust binary checks moving-boundary mechanics (plate penetration, upward bed
reaction, growing force, boundedness). External validation is performed by
`examples/footpad/sweep.py`, fitting the seated loading branch after 2 mm of
contact seating:

| Check | Criterion | Measured |
|---|---|---|
| Seated pressure-sinkage exponent | `n ∈ [0.824, 1.600]` | `n = 0.921` ✓ (was `0.970`) |
| Power-law fit quality | `R² ≥ 0.90` | `R² = 0.978` ✓ (was `0.960`) |
| Excess pressure rise | `≥ 500 Pa` | `1166.5 Pa` ✓ (was `1016.0`) |
| Seated branch monotonicity | no drop larger than 2% sample-to-sample | PASS (86 samples) ✓ |
| Negative control (`zero_g`) | zero-gravity case must be rejected by the same oracle | REJECTED (`n = 0.751`, `R² = 0.392`, `rise = 72.7 Pa`, rc=1) ✓ |

Measured 2026-12-26. **The gate passes, but the pass is weak evidence, now and before:**

- The pad carries its own stress, which raises the plate pressure by 3 to 13 %.
- The fit subtracts one pressure sample at the 2 mm seating depth, so `n` depends on it.
  Moving that depth between 1.5 and 2.5 mm moves `n` over `0.70–1.36` before the wall
  update and `0.81–1.24` after it.
- The verdict depends on settings that should not matter:

| Variant (not a gate) | before | after |
|---|---|---|
| as shipped | `0.970` PASS | `0.921` PASS |
| hydrostatic start | `0.628` FAIL | `0.752` FAIL |
| half plate speed | `0.859` FAIL (not monotone) | `0.947` PASS |
| 2.5 mm spacing | `0.546` FAIL | `0.603` FAIL |

- The reference is not like for like. It fits absolute pressure from first contact to
  30 mm at 5 g, over a bed with side walls; this gate fits the pressure increment from 2
  to 8.5 mm at 1 g. Absolute pressure fitted from the first sample to 8.5 mm gives
  `n = 0.23–0.38` in all variants above, against `1.07–1.48`.

The gate, its band and its config are unchanged.

The 2026-12-25 record was `n = 0.970`, `R² = 0.960`, rise `1016.0 Pa`. The record before it (`n = 0.975`, `R² = 0.947`, rise
`1454.2 Pa`) was already out of date: `ca17cb7` (2026-12-09), which gave the driven
plate extrapolated instead of continuity density, moved the rise to `1015.8 Pa`
(`n = 0.975`, `R² = 0.959`). The stress fixes changed it to `1016.0 Pa`.

![footpad pressure-sinkage validation](footpad/plots/footpad_bekker_validation.png)

**Honest weakness:** Validates the quasi-static seated loading branch only (not
dynamic touchdown transients), and depends on Adami pressure extrapolation and the μ(I)
wall stress for the frozen floor and the driven plate plus interior Marrone δ-SPH (`DELTA_SPH = 0.05`, explicit `grad_rho_valid` for
`det(B_i) > 0.75`) and `AV = (0.08, 0.60)` to damp acoustic pressure
oscillations under the penetrating plate.

---

## 4. Granular Column Collapse (`column_collapse`)

**Example & configs:** `column_collapse` (`config_sweep_a0p5.toml`,
`config_sweep_a1.toml`, `config_a.toml`, `config_b.toml`, `config_c.toml`,
`config_sweep_a3.toml`, `config_sweep_a6.toml`, `config_negctl.toml`).
**Evidence tier:** Experimental scaling envelope from Lube et al. (2005, *PRE*
**72**:041301) and Lajeunesse et al. (2005), consolidated by Lagrée, Staron &
Popinet (2011), *JFM* **686**:378,
DOI [10.1017/jfm.2011.335](https://doi.org/10.1017/jfm.2011.335), Eqs. (3.1)–(3.2).

### Cited experimental scaling envelope (LSP Eqs. 3.1–3.2)

Planar run-out scaling:
`(L_∞ − L_0)/L_0 ≃ λ_1 · a` (`a < a_0`, linear regime) and
`≃ λ_2 · a^α` (`a > a_0`, `α ≈ 2/3`, power-law regime):

| Source | `λ_1` | `λ_2` | `a_0` | at `a = 2` |
|---|---|---|---|---|
| Lube et al. 2005 (sand, rice, sugar) | `1.2` | `1.9` | `1.8–2.8` | `1.2 · 2 = 2.40` |
| Lajeunesse et al. 2005 (glass beads) | `1.8` | `2.3` | `3.0` | `1.8 · 2 = 3.60` |
| LSP 2011 μ(I) *continuum* (Gerris, diagnostic only) | `2.2` | `3.9` (`α=0.7`) | `≃ 7` | `2.2 · 2 = 4.40` |

Away from `a = 2`, the run-out acceptance band is the Lube/Lajeunesse
experimental envelope alone. The LSP continuum line is plotted separately as a
diagnostic and is never used to broaden the experimental tolerance. Deposit
height follows `H_∞/L_0 ≃ λ_3 · a` (`a < a_0`) / `λ_4 · a^α` (`a > a_0`),
spanning LSP continuum (`λ_4 ≃ 0.65, α ≃ 0.35 → 0.83`) to Lube experiment
(`λ_4 ≃ 1, α ≃ 0.4 → 1.32`); at `a = 2` the pass band is `[0.80, 1.70]`. Every
run also asserts arrest (`max speed < 1 m/s`) and bounded granular temperature
(`T < 1`).

### Aspect-ratio sweep & `a=2` resolution ladder (`sweep.py`)

Re-run 2026-12-27 on `x86_64` Linux after the `config_b` set-up was corrected, with interior-only Marrone
δ-SPH (`DELTA_SPH = 0.05`, explicit `grad_rho_valid` for `det(B_i) > 0.75`),
`AV = (0.08, 0.60)`, and unrenormalized `velgrad`. Per-case metrics, exit codes and platform:
[`column_collapse/plots/column_collapse_sweep_cases.csv`](column_collapse/plots/column_collapse_sweep_cases.csv).
`sweep.py` exits non-zero. "Was" gives the 2026-12-25 values, from before the granular wall update.

| Case | Spacing / particles | Expectation | Run-out band | Measured run-out | Height band | Measured height | Result |
|---|---|---|---:|---:|---:|---:|---|
| `a=0.5` (`config_sweep_a0p5`) | 5.0 mm | accept | `[0.60, 1.10]` | `0.58` (was `0.73`) | `[0.38, 0.62]` | `0.50` | **FAIL** (was PASS) |
| `a=1` (`config_sweep_a1`) | 5.0 mm | accept | `[1.20, 2.20]` | `1.15` (was `1.35`) | `[0.75, 1.25]` | `0.72` (was `0.69`) | **FAIL** |
| `a=2` (`config_a`, coarse) | 5.0 mm, 300 | accept | `[2.40, 3.60]` | `2.30` (was `2.50`) | `[0.80, 1.70]` | `1.07` (was `0.99`) | **FAIL** (was PASS) |
| `a=2` (`config_b`, medium) | 3.3 mm, 900 | accept | `[2.40, 3.60]` | `2.90` (`2.10` with gaps in the set-up; was `2.30`) | `[0.80, 1.70]` | `1.04` (`0.99` with gaps; was `0.95`) | **PASS** (corrected set-up; FAIL with gaps) |
| `a=2` (`config_c`, fine) | 2.5 mm, 2400 | accept | `[2.40, 3.60]` | `3.10` (was `3.30`) | `[0.80, 1.70]` | `1.03` (was `0.99`) | **PASS** |
| `a=3` (`config_sweep_a3`) | 5.0 mm | accept | `[3.95, 4.78]` | `3.90` (was `4.10`) | `[0.95, 2.02]` | `1.23` (was `1.17`) | **FAIL** (was PASS) |
| `a=6` (`config_sweep_a6`) | 5.0 mm | accept | `[6.27, 7.59]` | `7.50` (was `7.90`) | `[1.22, 2.66]` | `1.56` (was `1.52`) | **PASS** (was FAIL) |
| `a=2 negctl` (`config_negctl`) | 5.0 mm, 300 | reject | `[2.40, 3.60]` | `-0.10` | `[0.80, 1.70]` | `2.00` | **PASS by rejection** |

**Why the coarse run-outs fall:** walls used to supply less than `μ_s` times the normal
stress, so thin deposits slid too easily. The gated run-out moves in steps of `0.05`
(`a=0.5`), `0.1` (`a=1`) and `0.2` (`a=2`, `3`, `6`), and each new miss at 5 mm is one step.
The spacing matters more than the wall update (extra runs, not gates):

| Case (band) | Spacing | before | after |
|---|---|---:|---:|
| `a=0.5` (`[0.60, 1.10]`) | 5.0 / 3.3 mm | `0.73` / not run | `0.58` / `0.63` |
| `a=1` (`[1.20, 2.20]`) | 5.0 / 3.3 / 2.5 mm | `1.43` / `1.35` / `1.75` | `1.15` / `1.15` / `1.55` |
| `a=2` (`[2.40, 3.60]`) | 5.0 / 3.3 / 2.5 mm | `2.50` / `2.30` / `3.30` | `2.30` / `2.10` / `3.10` |
| `a=3` (`[3.95, 4.78]`) | 5.0 / 2.5 mm | `4.10` / `5.10` | `3.90` / `4.90` |

"Before" at `a=1` and `a=2` is the mean of 3 to 5 runs with starting positions moved by 10⁻⁴
of a spacing; the other entries are single runs. Run-out has not converged with either wall,
so these bands cannot choose between the walls.

**The 3.3 mm entries above have gaps.** Their 15 mm floor depth and 15 mm periodic width hold
4.55 layers of 3.3 mm. Four are placed, so the floor starts 1.8 mm below the bed and the
periodic direction is 1.8 mm short of parcels. `config_b` was set up like this until 2026-12-27.
With a floor and a width of 13.2 mm, which hold four whole layers (`a=2` is `config_b` as it is
now; the others are extra runs, not gates):

| Case (band) | 5.0 mm | 3.3 mm as run above | 3.3 mm, whole layers | 2.5 mm |
|---|---:|---:|---:|---:|
| `a=0.5` (`[0.60, 1.10]`) | `0.58` | `0.63` | `0.73` | not run |
| `a=1` (`[1.20, 2.20]`) | `1.15` | `1.15` | `1.45` | `1.55` |
| `a=2` (`[2.40, 3.60]`) | `2.30` | `2.10` | `2.90` | `3.10` |

Run-out then rises steadily with refinement. The `a=1` height stays low (`0.73 < 0.75`).

**`config_b` passes because its set-up was corrected, not because of the present wall.** The
earlier averaged wall passes the corrected case too, with `3.10` and height `1.00`. Measured
between layer centres, the distance is now `3.300 mm` across the periodic seam and from the floor
to the bed; both were `5.100 mm`. Bands, spacing, timestep, material and column are unchanged.

**Comparison without a wall model.** The same columns on a 25 mm bed of real parcels, where the
frozen floor is far from the flow, give a reference for the floor. Mean distance of the column
parcels from the centre, over `L_0`, at 5 mm spacing:

| Case | on real parcels | frozen floor, after | frozen floor, before |
|---|---:|---:|---:|
| `a=0.5` | `0.505` | `0.503` (`0 %`) | `0.539` (`+7 %`) |
| `a=1` | `0.726` | `0.754` (`+4 %`) | `0.848` (`+17 %`) |
| `a=2` | `1.179` | `1.205` (`+2 %`) | `1.283` (`+9 %`) |
| `a=3` | `1.541` | `1.626` (`+6 %`) | `1.723` (`+12 %`) |

The present floor is the closer one in every case and is not too strong. This comparison was
not repeated at finer spacing.

**Base friction of the references:** Lube et al. (2005) used paper-covered wood, found the
same run-out on sandpaper, and saw the main flow ride over a deposited layer of grains, so
a floor as rough as the bed is the right model. Lagrée et al. (2011) use no slip. The base
of Lajeunesse et al. (2005), which sets part of the band, is **unverified** here.

### Negative control — falsifiability guard

`column_collapse/config_negctl.toml` uses identical geometry, resolution, and
integration to `config_a`, but replaces glass-bead friction with an
over-frictional material (`μ_s = 2.0, μ_2 = 2.5`; friction angle `≈ 63°–68°`).
Declaring `[validation] expect = "reject"` inverts the verdict so the control
passes iff the same `[2.40, 3.60]` / `[0.80, 1.70]` band rejects the wrong
physics (`runout = -0.10 < 2.40` and `height = 2.00 > 1.70`). Running the real
granular material with `expect = "reject"` fails (`rc = 1`, proving the gate is
not vacuous).

![column-collapse aspect sweep vs reference bands](column_collapse/plots/column_collapse_reference_bands.png)

### Honest statement of remaining limitations

1. **`a=1` shortfall (height `0.72` vs `[0.75, 1.25]`, run-out `1.15` vs `[1.20, 2.20]`,
   FAIL):** The run-out passes at 2.5 mm (table above); the height does not. The
   ablations below used the averaged wall stress, with height `0.69` and run-out `1.35`. The
   glass-bead `μ(I)` model (`μ_s = 0.38`, `μ_2 = 0.64`) lands `0.06 L_0` below
   the Lube sand linear lower bound `0.75` at `a=1` while its run-out (`1.35`)
   sits inside `[1.20, 2.20]`. Nine controlled ablations (including
   15-layer resolution `H_0 = L_0 = 0.075 m` giving `0.71`, Marrone δ-SPH,
   Bonet–Lok `B_i⁻¹` on `velgrad`/`dρ/dt`/deviatoric stress, Balsara AV switch,
   `ρ ≥ ρ_c` floor, and higher `AV_ALPHA`) showed that this is not a resolution
   artifact and every modification that lifts `a=1` height into `[0.75, 1.25]`
   simultaneously brakes `a=2`/`a=3` below their run-out bands or over-runs
   `a=6`. The band is kept untouched and the miss stays honestly **FAIL**.
2. **`a=2` sits at the experimental transition `a_0`:** The `[2.40, 3.60]`
   window reflects published material/regime scatter across sand, rice, sugar,
   and glass beads, not a loosened numerical tolerance.
3. **`a=6` run-out near the upper edge (`7.50` vs `[6.27, 7.59]`, PASS):** it was `7.90`
   (FAIL) before the granular wall update. History before that: it was
   `7.50` before the stress fixes; the stress-rotation fix alone gives `7.10` and the
   kinetic-theory fix moves that to `7.90`. With the seed temperature changed by 0.01 %,
   0.1 % and ±1 %, the run-out is `7.10 / 7.10 / 7.50 / 7.90` before the stress fixes
   and `7.50 / 7.50 / 7.30 / 7.30` after, so the nominal verdict at `a=6` is within the
   scatter of the case. One of those five runs misses the band with either code. The
   height (`1.56`) is in band and the run-out stays below the LSP continuum line
   (`13.20`).
4. **`a=3` / `a=6` δ-SPH edge misses (history):** Replacing the implicit
   `grad_rho != [0, 0, 0]` gate with the explicit forwarded SoA flag
   `SphAtom::grad_rho_valid` (`det(B_i) > 0.75`) and pairing `DELTA_SPH = 0.05`
   with `AV = (0.08, 0.60)` brought both `a=3` (`4.10` in `[3.95, 4.78]`) and
   `a=6` (`7.10` in `[6.27, 7.59]`, now `7.50`, see item 3) inside
   their experimental bands at the time. The claim at the time that all three `a=2`
   resolutions also passed is not reproduced by current `main`; see item 5.
5. **`a=2` resolution study FAILS at the coarse resolution:** run-out is `2.30` (`config_a`,
   5.0 mm), `2.90` (`config_b`, 3.3 mm, 900 particles) and `3.10` (`config_c`, 2.5 mm) against
   `[2.40, 3.60]`; all heights are in band. `config_b` gave `2.10` until gaps in its set-up were
   closed (section 4). Run-out still rises with refinement, so this study does not demonstrate
   convergence. `config_a` exits non-zero and the band is not widened.

---

## 5. Lube et al. (2005) 1:1 Quasi-2D Granular Column Collapse (`bench_lube2005_granular_collapse`)

**Example & configs:** `bench_lube2005_granular_collapse` (`config_a0p5.toml`,
`config_a1.toml`, `config_a1p5.toml`, `config_a2.toml`, `config_a3.toml`,
`config_a5.toml`, `config_a7.toml`, `config_negctl.toml`; `a = 0.5`
resolution ladder `config_a0p5_dx3.toml`, `config_a0p5_dx2.toml`).
**Evidence tier:** Primary experimental paper replication — G. Lube,
H. E. Huppert, R. S. J. Sparks & A. Freundt (2005), *Phys. Rev. E* **72**,
041301, DOI [10.1103/PhysRevE.72.041301](https://doi.org/10.1103/PhysRevE.72.041301)
(Series A symmetric quasi-2D collapse of coarse quartz sand, Tables I & II:
`L_0 = d_i = 4.8 cm`, `ρ_s = 2600 kg/m³`, `d = 1.5 mm`, angle of repose
`θ_r = 31° → μ_s = tan(31°) = 0.6009`; paired with standard GDR MiDi / Jop
`μ(I)` closures `Φ_c = 0.60`, `μ_2 = 0.86`, `I_0 = 0.28`, `Δx = 4 mm`,
`dt = 2.0×10⁻⁵ s`).

### Quantitative observables and a priori Lube (2005) pass bands

1. **Dimensionless runout `(L_∞ − L_0)/L_0`** (Eqs. 3–4, Figs. 9–10): Series A
   `1.2 a` (`a ≤ 1.8`) / `1.9 a^{2/3}` (`a ≥ 2.8`) to Series B `1.6 a` /
   `2.2 a^{2/3}` ±15% experimental scatter (contiguous monolayer toe
   `h ≥ 0.5 Δx`, 2-bin gap guard).
2. **Dimensionless final height `H_∞/L_0`** (Eqs. 6–7, Fig. 11): `a ± 15%`
   (`a ≤ 1.15`); Series B `1.0 a^{2/5}` to Series A `1.1 a^{2/5}` ±15%
   (`a > 1.15`).
3. **Dimensionless collapse duration `t_∞ / √(L_0/g)`** (Eq. 17, Fig. 15):
   `3.3 a^{1/2} ± 25%` (`t_∞` measured at 95% of final front excursion).
4. **Transient `h(x, t)` profiles, front kinematics `D(T)`, & self-similar
   deposit area `A_n`** (Eqs. 8–11, Figs. 3, 12, 14, 16): `A_n = ∫_0^1
   (h/H_∞) d(x/L_∞) ∈ [0.30, 0.44]` around Lube's `A_n ≈ 0.37` for `a > 2.8`,
   plus free-fall top check `h_f = H_0 − ½ g t²` at `t = 83 ms` (Fig. 14 inset).

### Measured sweep (2026-12-26, `x86_64` Linux)

| Case | `(L_∞ − L_0)/L_0` (band) | `H_∞/L_0` (band) | `t_∞/√(L_0/g)` (band) | `A_n` (`a > 2.8`: `[0.30, 0.44]`) | Result |
|---|---:|---:|---:|---:|---|
| `a=0.5` | `0.375` (`[0.510, 0.920]`) | `0.500` (`[0.425, 0.575]`) | `2.716` (`[1.750, 2.917]`) | `0.739` (diag) | **FAIL** |
| `a=1.0` | `0.958` (`[1.020, 1.840]`) | `0.914` (`[0.850, 1.150]`) | `3.002` (`[2.475, 4.125]`) | `0.556` (diag) | **FAIL** (was PASS) |
| `a=1.5` | `1.792` (`[1.530, 2.760]`) | `1.098` (`[1.000, 1.488]`) | `3.503` (`[3.031, 5.052]`) | `0.491` (diag) | **PASS** |
| `a=2.0` | `2.208` (`[2.145, 3.747]`) | `1.239` (`[1.122, 1.669]`) | `4.146` (`[3.500, 5.834]`) | `0.512` (diag) | **PASS** |
| `a=3.0` | `3.708` (`[3.359, 5.263]`) | `1.488` (`[1.319, 1.963]`) | `4.861` (`[4.287, 7.145]`) | `0.437` | **PASS** |
| `a=5.0` | `5.375` (`[4.722, 7.398]`) | `1.850` (`[1.618, 2.408]`) | `5.647` (`[5.534, 9.224]`) | `0.434` | **PASS** |
| `a=7.0` | `6.708` (`[5.910, 9.258]`) | `2.129` (`[1.851, 2.755]`) | `6.433` (`[6.548, 10.914]`) | `0.436` | **FAIL** |
| `a=2.0 neg` | `1.875` (`[2.145, 3.747]`) | `1.389` (`[1.122, 1.669]`) | `4.646` (`[3.500, 5.834]`) | `0.580` (diag) | **PASS (rejected)** |

Runout before → after the granular wall update: `0.458 → 0.375` (`a=0.5`), `1.125 → 0.958`
(`1.0`), `1.875 → 1.792` (`1.5`), `2.792 → 2.208` (`2.0`), `3.792 → 3.708` (`3.0`),
`5.458 → 5.375` (`5.0`), `6.958 → 6.708` (`7.0`). Walls now supply their full friction, which
shortens the low columns. At `a = 1.0` the two walls agree on finer
grids: `0.990` at 3 mm (below `1.020`) and `1.396` at 2 mm (in band), before and after.

`a = 7.0` ran on 2 ranks, as in the earlier records, and misses the duration band
(`6.433 < 6.548`, was `6.505`). One front sample is `0.071` in these units, and a serial run
was not repeated. The other cases are serial.

**Negative control.** The over-frictional control (`μ_s = 2.0`) still moves when it is
measured, so its runout scatters. Sixteen seed temperatures (changed by up to 2 %) per wall
model give:

| Wall model | Wrongly accepted | Runout range (band starts at `2.145`) |
|---|---:|---:|
| averaged stress (until 2026-12-25) | 3 of 16 | not recorded for every run |
| own shear, rest averaged (intermediate) | 1 of 16 | `1.625–3.042` |
| own stress (current) | 0 of 16 | `1.708–2.125` |

The largest current value is one profile bin below the band, so the margin is thin.

![Lube 2005 scaling and front kinematics](bench_lube2005_granular_collapse/plots/lube2005_scaling.png)

![Lube 2005 transient and self-similar profiles](bench_lube2005_granular_collapse/plots/lube2005_profiles.png)

![Lube 2005 a = 0.5 vertical-resolution study](bench_lube2005_granular_collapse/plots/lube2005_a0p5_resolution.png)

Regenerated by `python3 examples/bench_lube2005_granular_collapse/sweep.py`.

**Honest weakness:**
1. **`a = 0.5` shallow-column shortfall (FAIL):** At `L_0 = 4.8 cm` and
   `Δx = 4 mm`, `a = 0.5` has only 6 vertical fluid layers (`H_0 = 24 mm`) and
   under-predicts runout (`0.375 < 0.510`); its duration is in band (`2.716`).
   With only `Δx` and a Courant-matched `dt` changed, runout is `0.375 / 0.469 / 0.521`
   (was `0.458 / 0.469 / 0.604`) and `t_95/√(L_0/g)` is `2.716 / 2.359 / 2.359` at
   `Δx = 4 / 3 / 2 mm`. The 12-layer rung passes all bands, but only with the `0.5 Δx`
   toe threshold; a fixed 2 mm threshold gives `0.479`. The ladder is **not converged**
   and the 16-layer rung is **WITHHELD** (time budget). See
   [`bench_lube2005_granular_collapse/README.md`](bench_lube2005_granular_collapse/README.md#a--05-matched-vertical-resolution-study)
   and `plots/lube2005_a0p5_resolution.{csv,png}`.
2. **Periodic-`y` slab vs. 10 cm channel sidewalls:** Neglects Plexiglas/wood
   sidewall drag (which Lube Sec. IV.B notes is minimal during spreading for
   `a ≤ 8` but affects late-stage thin avalanching).
3. **Unmeasured μ(I) closures:** Lube et al. (2005) report `ρ_s`, `d`, and
   `θ_r`, not `μ_2` or `I_0`; those use standard GDR MiDi / Jop (2006) values.
4. **High-`a` arrest time and `A_n` bias:** `t_∞` (`t_95`) runs `15–26%` below
   `3.3 a^{1/2}` and `A_n ≈ 0.43–0.44` sits slightly above Lube's `0.37`,
   reflecting the sharper SPH arrest and slightly thicker monolayer toe at
   `Δx = 4 mm` compared to `d = 1.5 mm` sand grains.

---

## 6. SPHERIC Benchmark Test #2 — 3-D Dam-Break Wave Impact on a Box (`bench_spheric_test2`)

**Example & configs:** `bench_spheric_test2` (`config_coarse.toml`,
`config_medium.toml`, `config_fine.toml`, `config_negctl.toml`).
**Evidence tier:** Primary experimental benchmark replication — K. M. T.
Kleefsman, G. Fekken, A. E. P. Veldman, B. Iwanowski & B. Buchner (2005),
*J. Comput. Phys.* **206**(1):363–393,
DOI [10.1016/j.jcp.2004.12.007](https://doi.org/10.1016/j.jcp.2004.12.007),
and official SPHERIC Test 2 MARIN experimental dataset (`SPHERIC_Test2.zip` /
`test_case_2_exp_data.xls`, committed in
`examples/bench_spheric_test2/data/marin_exp_data.csv` with the known raw-xls
`H1`/`H3` column swap corrected to physical Fig. 1 / Fig. 6 positions).

1:1 geometry (`3.22 × 1.00 × 1.00 m` open-roof tank, `1.228 × 1.00 × 0.55 m`
water column, `0.161 × 0.403 × 0.161 m` box obstacle centered at `x = 0.744 m`,
`H1–H4` centerline wave gauges, `P1–P8` front/roof pressure sensors, `t ∈ [0, 6] s`)
exercising `soil_sph_constitutive::NewtonianFluidParams` WCSPH (Tait EOS `γ = 7`,
`c_0 = 35 m/s`, `ρ_0 = 1000 kg/m³`, `μ = 1.002×10⁻³ Pa·s`, interior Marrone
δ-SPH `δ = 0.1`, Adami hydrostatic wall extrapolation).

### Measured sweep (`macos-arm64-a` / `macos-arm64-b`, `aarch64-apple-darwin`)

| Case | `H1, H2, H3, H4` NRMSE (`≤0.15, 0.12×3`) | `P1` arr. (`0.395±0.10 s`) | `P1` 20 ms peak (`9.85±35% kPa`) | `P1, P3` NRMSE (`≤0.25`) | `ρ_max/ρ_0` (`≤1.05`) | Mass drift (`≤1e-6`) | Verdict |
|---|---|---:|---:|---|---:|---:|---|
| `coarse_dx050` (`50 mm`, 4 ranks, `macos-arm64-b`, 413 s) | `0.098, 0.065, 0.067, 0.082` ✓ | `0.430 s` ✓ | `15.86 kPa` ✗ | `0.637, 0.418` ✗ | `1.147` ✗ | `5.16%` ✗ | **FAIL** |
| `medium_dx037` (`36.7 mm`, 6 ranks, `macos-arm64-b`, 892 s) | `0.114, 0.069, 0.062, 0.044` ✓ | `0.425 s` ✓ | `16.73 kPa` ✗ | `0.387, 0.282` ✗ | `1.216` ✗ | `12.90%` ✗ | **FAIL** |
| `fine_dx028` (`27.5 mm`, 6 ranks, `macos-arm64-a`, 1540 s) | ran to `t = 3.94 s` (step 17,900/27,273) | — | — | — | `1.152` (3.5 s) | `2.3%` (3.6 s) | **FAIL** (panic) |
| `negctl_zerog` (`50 mm`, `g_z=0`, 4 ranks, `macos-arm64-a`, 159 s) | `0.387, 0.347, 0.229, 0.506` | none | `0.00 kPa` | `0.640, 0.515` | `1.000` | `0.00%` | **PASS (rejected)** |

![SPHERIC Test 2 wave heights H1-H4](bench_spheric_test2/plots/spheric_test2_wave_heights.png)

![SPHERIC Test 2 impact pressures P1-P8](bench_spheric_test2/plots/spheric_test2_pressures.png)

Regenerated by `python3 examples/bench_spheric_test2/sweep.py` (or `--plot-only`
from committed CSVs).

**Honest weakness:**
1. **Unstabilized `Re ~ 10⁶` impact pressure ringing (`AV = 0`):** `soil_sph_physics`'s
   `Newtonian` path has interior Marrone δ-SPH (`δ = 0.1`) and physical Morris
   viscosity (`μ = 1.002×10⁻³ Pa·s`), with zero Monaghan artificial viscosity.
   While all four wave gauges `H1–H4` (`4.4–11.4%` NRMSE) and impact arrival
   timings (`0.425 s` vs `0.395 s`) pass cleanly, acoustic slamming waves ring
   at `±5–10 kPa` on `P1–P8` and overshoot `P1` peak (`15.9–16.7 kPa` vs
   `9.85 kPa`).
2. **Wall leakage (`5.2–12.9%` mass drift):** `Newtonian` momentum omits the
   short-range wall non-penetration repulsion used by `Granular`, allowing
   rarefied (`p_f = 0`) splash particles to penetrate the 3-layer vertical walls.
3. **Fine-resolution `t = 3.94 s` instability:** Without artificial viscosity,
   rarefied splash particles hitting the `ρ_min = 0.01 ρ_0` floor experience
   `p/ρ²` blowup upon bore re-impact, triggering a multi-subdomain migration
   panic in `soil_core::comm::exchange`.

---

## Calibration Constants & Provenance

Glass-bead `v0` defaults in `soil_sph_constitutive::MaterialParams::glass_beads_v0()`:

| Symbol | Meaning | Value | Source / Provenance |
|---|---|---|---|
| `ρ_s` | Solid grain density | `2500 kg/m³` | Glass beads (Salehizadeh & Shafiei 2019; Dunatunga & Kamrin 2015 uses `2450`) |
| `d` | Grain diameter | `0.5 mm` | Standard glass-bead benchmark scale |
| `Φ_c` | Critical packing fraction | `0.60` | Jop et al. (2006) / Dunatunga & Kamrin (2015) |
| `ρ_c` | Critical density `Φ_c ρ_s` | `1500 kg/m³` | Dunatunga & Kamrin (2015) |
| `μ_s` | Static friction coefficient | `0.38` (`≈ 20.9°`) | Jop et al. (2006), `0.382`; Dunatunga & Kamrin (2015), `0.3819` |
| `μ_2` | Limiting friction coefficient | `0.64` (`≈ 32.8°`) | Jop et al. (2006), `0.643`; Dunatunga & Kamrin (2015), `0.6435` |
| `I_0` | Inertial-number scale | `0.28` | Jop et al. (2006), `0.279` |
| `ν` | Poisson ratio | `0.30` | Dunatunga & Kamrin (2015) |
| `e` | Restitution coefficient (KT branch) | `0.70` | Smooth-sphere collisional baseline |
| `K` | Effective WCSPH bulk modulus | `3.75×10⁶ Pa` (`c_s = 50 m/s`) | Weak-compressibility criterion `c_s ≥ 10 v_max` |
| `G` | Elastic shear modulus | `1.7308×10⁶ Pa` | `3(1 − 2ν)/(2(1 + ν)) · K` |

---

## Demos (NOT Part of the External Validation Set)

These examples have internal PASS/FAIL smoke checks, but they check
`dev_soil_sph` against itself rather than an independent experimental or
cross-code reference. They stay in `examples/` and keep their self-checks, but
are excluded from `ci_validation.py` external validation claims:

| Example | What it demonstrates | Why not an external validation |
|---|---|---|
| [`conduction_test`](conduction_test) | SPH Brookshaw/Cleary Laplacian for `∇·(κ∇T)` | Self-consistent operator unit check (analytic slope self-check) |
| [`defluidization`](defluidization) | KT-to-contact stress hand-off transient (`T` cools, `ρ` rises past `ρ_c`, contact takes over) | Qualitative transient without an independent oracle yet — **load-bearing SPH–CFD plume-surface coupling seed** |
| [`haff_cooling`](haff_cooling) | Granular-temperature Haff-law decay `T(t) = T_0/(1 + t/τ)²` (KT branch) | Self-consistent operator showcase, no external data |
| [`shear_heating`](shear_heating) | KT shear-production balance under Lees–Edwards shear → Bagnold `T ∝ γ̇²` | Self-consistent operator showcase, no external data |

---

## Stack Revalidation Log

- **2026-12-07** (`7100d30` / `0fcd6ba`, `grass` `becbc61e`, `soil` `3c274b68`, hosts `macos-arm64-b` and `macos-arm64-a` / `aarch64-apple-darwin`, `rustc 1.100.1`):
  - Refreshed validation ledger after Adami boundary extrapolation, interior-only Marrone δ-SPH (`DELTA_SPH = 0.05`, explicit `grad_rho_valid` for `det(B_i) > 0.75`), `AV = (0.08, 0.60)`, static/driven boundary separation, and register Neumaier compensated summation.
  - `cargo test --release --workspace` (33 unit tests passed; 1 doc-test passed, 2 ignored), `cargo clippy --workspace --all-targets -- -D warnings` (PASS), and `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` (PASS).
  - Full validation run: **5/6 gates PASS, 1/6 honest FAIL**: `rest_state` (`4.735e-15 m/s`), `hydrostatic_column` (`ratio = 0.9896`, `p_min = +43.98 Pa`, `ρ spread = 0.018%`), `simple_shear_mu_i`, `footpad` (`n = 0.975`, `R² = 0.947`, `rise = 1454.2 Pa`; zero-g rejected), and `column_collapse` MPI 1/2/4-rank invariance (`0.000e+00 m` bit-exact) all PASS; `column_collapse` aspect sweep passes `a=0.5`, `a=2` (`a/b/c`), `a=3`, `a=6`, and `negctl`, leaving only `a=1` height (`0.69 < 0.75`) as an honest FAIL.
- **2026-12-07** (`grass` `becbc61e`, `soil` `3c274b68`, host `linux-x86_64` / `x86_64-unknown-linux-gnu`; fallback via `qsub -q build` while Macs were at disk capacity):
  - Updated `soil_sph_atom` insertion to SOIL's transactional `ParticleStore::push_default_local` facade with globally deterministic tags/counts and switched `.nlocal`/`.natoms` field reads to accessor methods.
  - All 31 workspace unit tests and 1 doc-test passed; every validation metric reproduced committed numbers with **zero numerical drift**.
  - Added and passed the `column_collapse` MPI 1/2/4-rank invariance gate (`profile_Linf = 0.000e+00 m`).
  - Re-ran the `defluidization` demo smoke check: `T: 0.0500 -> 6.4361e-8 m²/s²`, `mean rho: 1375 -> 1482.5 kg/m³` (`max rho = 1500.3`), `70%` contact-supported, `bed height: 0.050 -> 0.0439 m`, `max speed: 1.763e-3 m/s` (PASS; still a demo, not an external validation).
- **2026-12-09** (`main` at `8fdcea4`, sweep host `macos-arm64-a` = `macos-arm64-a` / `arm64` Darwin; MPI gate host `macos-arm64-a`):
  - Stale-evidence refresh of `column_collapse` only. `sweep.py` exits non-zero: `a=1` height `0.69 < 0.75` **FAIL** (run-out now `1.35`, was recorded `1.45`), `a=2` `config_b` run-out `2.30 < 2.40` **FAIL** (was recorded as `2.50` PASS), `a=6` `7.50 / 1.49` PASS (was recorded `7.10 / 1.48`); `a=0.5`, `config_a`, `config_c`, `a=3`, `negctl` unchanged and PASS. MPI 1/2/4-rank invariance still bit-exact PASS, with `max_speed = 8.118e-2`, `max_t = 5.635e-6` (was recorded `8.126e-2` / `5.609e-6`). No band changed. The 2026-12-07 entry above is superseded for these cases.
- **2026-12-25** (soil `7316cc8` → `70cf05f`, `grass` unchanged at `3e00781`; `x86_64` Linux):
  - **Why:** the co-rotational stress term had the wrong sign for `L_ab = ∂v_a/∂x_b`; the kinetic viscosity had an extra `1/Φ` and the kinetic conductivity used 75 instead of 150. The soil update removes duplicated ghosts on narrow sub-domains.
  - **Verdicts that changed:** `column_collapse` `a=6` run-out `7.50` PASS → `7.90` **FAIL**; `bench_lube2005_granular_collapse` `a=7.0` `t_∞` `6.576` PASS → `6.505` **FAIL**. No band, tolerance, config or calibration was changed.
  - **Still failing:** `column_collapse` `a=1` height and `a=2` `config_b` run-out; Lube `a=0.5` run-out.
  - **Unchanged values:** `simple_shear_mu_i`, `hydrostatic_column`, `rest_state`; their committed figures are the earlier ones.
  - **The soil update alone** changes no run-out, height or `footpad` result in the seven runs compared; the `a=1` maximum speed moves in its last printed digit.
  - **Demos:** `shear_heating` Bagnold `T_ss` `3.4242e-4` → `2.2030e-4 m²/s²`; `conduction_test` `κ(T_0)` `0.2533` → `0.3645 Pa·s`; self-check errors stay `0.040` and `0.041`.
  - **Rank invariance:** 1/2/4 ranks still agree in `column_collapse` `config_a` and `free_surface_profile`. Longer collapses do not stay bit-exact: Lube `a=7.0` on 1 and 2 ranks is identical to step 4000, differs by `10⁻¹⁶ m` at step 6000 and in the third digit of kinetic energy by step 15000, before and after the fixes.
  - **Not re-run:** `bench_spheric_test2`, `bench_dualsphysics_floating_box`.
- **2026-12-26** (granular walls; soil `f3809d9`, `grass` unchanged; `x86_64` Linux):
  - **Why:** frozen granular walls averaged the deviatoric stress of the bed above but extrapolated its pressure to their own depth. The bed stress is capped at `μ_s` times the lower pressure above, so a floor could not supply `μ_s` times the normal stress, and thin beds slid below the friction limit.
  - **Change:** a granular wall now evolves its whole deviatoric stress with the μ(I) return map at the extrapolated pressure, from its own velocity gradient. The `0.15 μ_s` contact friction on fluid below `ρ_c` is removed; the short-range wall repulsion stays, because it keeps particles out of the wall and carries no friction.
  - **Factor of two in the wall strain rate:** a wall particle measures the bed's motion relative to itself on one side only, so a flat wall fills half its kernel. The no-slip image velocity `2 v_w − v_f` fills the other half, which doubles the strain rate; the spin is left as measured. This is a derived convention, not a fit. It assumes that the bed sticks at the centre of the first wall particle: the doubled value is then `0.98` of the true strain rate at a flat wall, but `0.52` if the bed sticks at the wall face, half a spacing higher.
  - **Where the factor is approximate** (doubled over true strain rate): `0.95–0.98` on staircase walls at 15 to 45 degrees, `0.87` under a bed one layer thick, `0.77` in the particle nearest a corner or the free surface, `1.19` at a convex edge, and `1.96`, about twice too high, for a buried plate one particle thick with bed on both sides. Plates of two or more layers are at `1.09` or less. A wall that turns together with its bed sees a false strain rate of `0.28` times the rotation rate (derived, not run).
  - **What the factor changes:** the elastic stiffness of the wall, not its strength. Factors 1, 2 and 3 give a mean collapse spread of `0.755`, `0.754`, `0.753` (`a=1`) and `1.212`, `1.205`, `1.198` (`a=2`). An elastic mode analysis finds sways decaying up to a factor of about 2 and growing at 3.
  - **Static bed between side walls:** an intermediate version took only the shear traction from the wall itself. A sideways sway of a static bed 40 mm wide and 160 mm high then grew from round-off to `12 mm/s`, because a partly averaged stress does not follow from any stored energy and feeds energy into the bed. It grows without yielding and does not depend on the timestep. With the whole stress carried by the wall the sway decays: seven silos (30 to 60 mm wide, 30 to 160 mm high) at 5 mm spacing, and 40 x 160 mm at 2.5 mm, stay below `4e-5 m/s` after 0.2 s and end below `2e-6 m/s` after 1 s. The wall pressure is still averaged from the bed, so a small energy source remains, which the artificial viscosity outweighs. `cargo test -p soil_sph_core --test static_silo` rejects the intermediate version, but it also passes with factors 1 and 3, so it does not test the factor; its one-second case is ignored by default.
  - **Incline (`μ_s = 0.38`, speed of the lowest layer):** 5 mm spacing after 100 ms: slope 0.36, 6 layers: `15.4 mm/s` → below `0.001 mm/s`; slope 0.37, 12 layers: `13.6 mm/s` → below `0.001 mm/s`. 2.5 mm spacing, 12 layers, slope 0.36: mean speed `0.0004 mm/s` and falling after 2 s; the intermediate version crept at `0.1–0.8 mm/s` there. At slope 0.40 the bed flows.
  - **Flow just above the limit (slope 0.41, 30 mm bed, mean speed 0.15 s after release):** a one-dimensional μ(I) solution on a no-slip base gives `36.6 mm/s`; the present wall gives `36.5` and `37.4 mm/s` at 5 and 2.5 mm spacing, the averaged wall gave `68` and `49 mm/s`. At `μ_s = 0.55`, slope 0.58, the solution is `36.8` and the present wall gives `39.0` and `47.7 mm/s`: at 2.5 mm the bed is 30 % too fast through slip inside the bed, which occurs with every wall tried.
  - **New option:** `wall_friction` on a frozen granular block caps the wall traction at that coefficient, for walls smoother than the bed. No shipped config sets it. It holds correctly (`0.25` holds at slope 0.24), but a sliding bed feels up to 13 % more friction than stated, because artificial viscosity adds to it: `0.20` gives a traction ratio of `0.203` at 0.02 m/s and `0.225` at 0.05 m/s. Use it for slow sliding.
  - **PASS → FAIL:** `column_collapse` run-out at 5 mm: `a=0.5` `0.73` → `0.58`, `a=2` `2.50` → `2.30`, `a=3` `4.10` → `3.90`; Lube `a=1.0` runout `1.125` → `0.958`.
  - **FAIL → PASS:** `column_collapse` `a=6` run-out `7.90` → `7.50`, within scatter.
  - **Still failing:** `column_collapse` `a=1` (now run-out too) and `a=2` `config_b`; Lube `a=0.5` runout and `a=7.0` duration.
  - **Still passing with new values:** `hydrostatic_column` `0.9896` → `0.9957` (weak evidence, §1); `footpad` `n` `0.970` → `0.921`.
  - **Unchanged values:** `rest_state`, `simple_shear_mu_i`, `sdf_wall_verify`; their committed figures are the earlier ones.
  - No band, tolerance, config or calibration changed. The `column_collapse` rank gate now compares every field at step 4000 and no longer gates the final maximum speed (`VERIFICATION.md` §2).
  - **Not re-run:** `bench_spheric_test2`, `bench_dualsphysics_floating_box`. Their fluid path does not use the wall stress.
- **2026-12-27** (lattice layer count; `x86_64` Linux):
  - **Why:** the insert lattice rounded `length / spacing` down, so a length that is a whole number of spacings lost a layer when round-off put the quotient just below it: `[-0.4125, -0.4]` at `0.00625` gave 1 layer, not 2. It depends on the position of the block as well as its size.
  - **Change:** a quotient within `1e-6` of a whole number counts as whole. Any other length still rounds down: the layers start at the lower side and the gap is at the upper side. Only a block thinner than one layer is centred. A frozen block, or any block along a periodic axis, that leaves more than 1 % of a layer empty now prints a warning.
  - **No shipped `.toml` config had lost a layer.** The 28 granular configs insert the same number of parcels before and after; for the 8 fluid configs the count was computed, not run. No result in this file changes for this reason.
  - **Built a layer short, in scripts and tests (every gate passes before and after):**
    - `sdf_wall_verify` sphere bounce: 49 parcels, not the 64 documented. Energy error `1.654e-6` → `1.463e-6` (STL) and `2.828e-6` → `2.271e-6` (analytic), momentum parity `8.761e-3` → `7.649e-3`.
    - Dam break in the `soil_sph_core` unit test and in `wcsph_verify/mpi_invariance.py`: the right wall had 2 of 3 layers and the floor 45 of 46. The unit test's surge front `1.953` and height `0.739` do not change.
    - Rigid-body impact unit test: the block had 1 of 2 layers. Its mass `2.25` → `4.50 g`, peak bed reaction `3.20` → `4.79 N`, final speed `-0.083` → `-0.167 m/s`.
    - `two_stage_run`: a four-layer cube held 27 parcels, and the test expected 27. It now holds and expects 64.
  - **Shipped configs that do not hold whole layers (now warned):** `column_collapse` `config_b` (floor depth and periodic width 4.55 layers, corrected in the next entry), the Lube 3 mm config (floor length 106.67 layers, at its far ends) and the four `bench_spheric_test2` tanks.
  - **Same round-off in the profile bins:** the centre-height bin could be one bin too far left, and some collapse profiles lacked their last bin on the right. Reported metrics are unchanged: `column_collapse` sweep, `free_surface_profile` (toe `0.04750`, `A_n` `0.7150`, `t95` `0.1000`) and Lube at 3 mm (runout `0.469`). The `free_surface_profile` centre heights move by less than `1e-14` of their value.
  - No band, tolerance, config or calibration changed.
- **2026-12-27** (`column_collapse` `config_b` set-up; `x86_64` Linux):
  - **Why:** its 15 mm floor depth and periodic width hold 4.55 layers of 3.3 mm. Four were placed, which left 1.8 mm empty under the bed and across the periodic seam.
  - **Change:** `y_high`, both blocks and the floor depth (with `z_low`) are now 13.2 mm, four whole layers. The parcel counts stay at 1248 in the floor and 900 in the column. The last 2.6 mm of the floor in `x`, beyond the deposit, stay empty.
  - **FAIL → PASS:** run-out `2.10` → `2.90`, height `0.99` → `1.04`. This is a corrected set-up, not a success of the present wall: the earlier averaged wall gives `3.10` and passes too.
  - The other seven sweep cases are unchanged, and `sweep.py` still exits non-zero on `a=0.5`, `a=1`, `config_a` and `a=3`. No band or limit changed.
  - **New warning:** a block of whole layers in a slightly longer periodic domain leaves the same gap and printed nothing. It is now reported when the gap is shorter than the kernel support. Blocks that touch in line count as one, so a neighbour that fills only part of the gap does not hide it. A neighbour beside only part of the block still counts. A block longer than its periodic domain is reported too. No shipped config triggers either warning. A block with a bound or spacing that is not finite is now refused; with a `nan` bound it was left out silently.

---

## 7. Floating Box in Regular Waves — DualSPHysics `CaseFloatingWavesVal2` / Ren et al. (2015) (`bench_dualsphysics_floating_box`)

**Ledger row:** Floating box FSI in piston waves | [`bench_dualsphysics_floating_box`](bench_dualsphysics_floating_box/README.md) | Experiment (Ren, He, Dong & Wen 2015, *Appl. Ocean Res.* **50**:1–12, doi:10.1016/j.apor.2014.12.003; motion record shipped with DualSPHysics v5 `12_FloatingWaves`) | heave/pitch amplitude `±20 %`, phase `≤ T/8`, surge drift `±25 %`, mass `≤ 1e-12`, rigidity `≤ 1e-9 m`, energy residual `≥ −1 % W`, still-water control `< 5 %` | heave `−2.7/−2.7/−3.8 %` and all phases, mass, rigidity **PASS**; pitch `−31/−38/−51 %` (worsening with refinement), surge drift `−30.5/−24.6/−28.0 %`, still-water pitch `11.9 %` **FAIL** | **FAIL**

**Example:** `bench_dualsphysics_floating_box` (`config_{coarse,medium,fine,negctl}.toml`, generated by `gen_configs.py`).
**Evidence tier:** experimental time histories. A 0.3 × 0.2 m box with relative density 0.5 floats in
water 0.4 m deep, driven by 2nd-order piston waves (H = 0.10 m, T = 1.2 s). Coupling:
`SphRigidBodyPlugin` (quaternion 6-DOF, constrained to surge/heave/pitch) with Tait WCSPH, δ-SPH,
laminar viscosity, and Adami moving-wall boundaries. The flume is quasi-2-D (periodic y).

| case (host; `aarch64-apple-darwin` unless noted) | heave A / lag | pitch A / lag | surge drift | mass / rigidity | energy min residual | verdict |
|---|---|---|---|---|---|---|
| coarse 25 mm, 4 ranks (`macos-arm64-b`, 1286 s) | −2.7 % / −0.03 s ✓ | −30.9 % ✗ / −0.05 s ✓ | −30.5 % ✗ | 0 / 3.9e-16 m ✓ | −1.07 % ✗ | FAIL |
| medium 16.7 mm, 8 ranks (`macos-arm64-a`, 4183 s) | −2.7 % / −0.02 s ✓ | −37.8 % ✗ / −0.02 s ✓ | −24.6 % ✓ | 0 / 3.9e-16 m ✓ | −0.98 % ✓ | FAIL |
| fine 12.5 mm, 10 ranks (`linux-x86_64`, `x86_64-linux`, 5940 s) | −3.8 % / −0.02 s ✓ | −51.0 % ✗ / −0.03 s ✓ | −28.0 % ✗ | 0 / 3.9e-16 m ✓ | −0.85 % ✓ | FAIL |
| still water 25 mm, 2 ranks (`macos-arm64-a`, 2354 s) | 4.2 % of wave response ✓ | 11.9 % ✗ | 3.5 % ✓ | 0 ✓ | — | FAIL |


Gauge 1 records an incident wave height of 0.110 / 0.104 / 0.098 m against the 0.10 m target, so the
pitch deficit is a body-response error, not a wave-generation error. The pitch error grows with
refinement (−31 → −38 → −51 %) while heave stays within 4 %, so the pitch response is diverging from
the experiment, not converging toward it.

**Honest weakness:** Pitch is underpredicted by a third to a half, and the error grows with refinement.
The candidate causes are untested:
- laminar viscosity, where DualSPHysics uses artificial viscosity α = 0.01;
- the sponge layer in place of the 1:7 beach (reflections cause a visible beating in pitch);
- the real box mass and inertia from Ren et al. (2015), which we did not have;
- a resolution-dependent bias in the wall-pressure torque on the box.

The still-water box pitches up to ±2° from lattice settling. The energy budget leaves out Tait elastic
energy, so it is approximate. Only one experimental realisation is available, with no uncertainty band,
and its surge origin is unknown, so surge is compared as a displacement. No code-to-code DualSPHysics run
was made. Full details are in [`bench_dualsphysics_floating_box/README.md`](bench_dualsphysics_floating_box/README.md).
