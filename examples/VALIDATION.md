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

**Latest full verification:** `2026-12-07` on `Elizabeths-Mac-Mini-2`
(`aarch64-apple-darwin`, `arm64`, `rustc 1.100.1`), `cargo test --release --workspace`
(33 unit tests passed; 1 doc-test passed, 1 doc-test ignored in `soil_sph_core`),
`cargo clippy --workspace --all-targets -- -D warnings` (PASS),
`RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` (PASS), and full
validation sweep (**5/6 gates PASS, 1/6 honest FAIL**).

---

## Summary Ledger

| Gate | Example(s) | Evidence tier | Pass band | Measured (`Elizabeths-Mac-Mini-2`, `arm64`) | Verdict |
|---|---|---|---|---|---|
| Hydrostatic column & tensile stability | [`hydrostatic_column`](hydrostatic_column/README.md) | Analytical hydrostatic balance + literature stability criterion (Bui et al. 2008) | `dp/dz / (-ρg) ∈ [0.7, 1.3]` (regression floor `≥ 0.9800`), `p_min ≥ -0.5% · ρgH` (`-3.31 Pa`), density spread `< 2%` | ratio `0.9896` (`-14562.2` vs `-14715.0 Pa/m`), `p_min = +43.98 Pa`, density spread `0.018%` | **PASS** |
| μ(I) return-map recovery | [`simple_shear_mu_i`](simple_shear_mu_i/README.md) | Empirical flow law (Jop, Forterre & Pouliquen 2006; GDR MiDi 2004) | `(μ_s, μ_2, I_0)` within 2% of `(0.380, 0.640, 0.280)`, max residual `≤ 5e-3`, RMS `≤ 2e-3`, I-collapse `≤ 5e-3` | `(0.38001, 0.63985, 0.28042)`, max `1.87e-4`, RMS `5.17e-6`, I-collapse `1.62e-3` (all 6 checks PASS) | **PASS** |
| Footpad bearing/sinkage | [`footpad`](footpad/README.md) | Empirical law + cross-code DEM (Bekker 1956/1969; Wong 2008; DIRT DEM) | `n ∈ [0.824, 1.600]`, `R² ≥ 0.90`, rise `≥ 500 Pa`, monotone (`≤ 2%` drop), zero-g rejected | `n = 0.975`, `R² = 0.947`, rise `1454.2 Pa` (83 samples), zero-g rejected (`n = 0.690`, `R² = 0.342`, `84.8 Pa`) | **PASS** |
| Column collapse aspect sweep | [`column_collapse`](column_collapse/README.md) | Experimental envelope (Lube et al. 2005; Lajeunesse et al. 2005; LSP 2011 Eqs. 3.1–3.2) | Lube/Lajeunesse run-out & LSP height bands across `a = 0.5, 1, 2, 3, 6`, `a=2` `config_a/b/c`, plus `negctl` | `a=0.5`, `a=2` (`a/b/c`), `a=3`, `a=6`, `negctl` **PASS**; `a=1` height `0.69 < 0.75` **FAIL** | **FAIL** |
| Lube et al. (2005) 1:1 granular collapse | [`bench_lube2005_granular_collapse`](bench_lube2005_granular_collapse/README.md) | Experimental paper replication (Lube et al. 2005, *PRE* **72**:041301, coarse quartz sand, `L_0 = 4.8 cm`) | Runout (Eqs. 3–4), height (Eqs. 6–7), duration `3.3 a^{1/2} ± 25%` (Eq. 17), `A_n ∈ [0.30, 0.44]` for `a > 2.8` (Eq. 11), plus `negctl` | `a=1.0, 1.5, 2.0, 3.0, 5.0, 7.0`, `negctl` **PASS** (7/8); `a=0.5` shallow 6-layer runout `0.458 < 0.510`, `t_∞ = 2.931 > 2.917` **FAIL**; `a=0.5` resolution ladder `Δx = 4/3/2 mm` runout `0.458/0.469/0.562`: 12-layer rung **PASS**, not converged | **FAIL** |
| Column collapse aspect sweep | [`column_collapse`](column_collapse/README.md) | Experimental envelope (Lube et al. 2005; Lajeunesse et al. 2005; LSP 2011 Eqs. 3.1–3.2) | Lube/Lajeunesse run-out & LSP height bands across `a = 0.5, 1, 2, 3, 6`, `a=2` `config_a/b/c`, plus `negctl` | `a=0.5`, `a=2` (`config_a`, `config_c`), `a=3`, `a=6`, `negctl` **PASS**; `a=1` height `0.69 < 0.75` **FAIL**; `a=2` `config_b` run-out `2.30 < 2.40` **FAIL** | **FAIL** |
| Lube et al. (2005) 1:1 granular collapse | [`bench_lube2005_granular_collapse`](bench_lube2005_granular_collapse/README.md) | Experimental paper replication (Lube et al. 2005, *PRE* **72**:041301, coarse quartz sand, `L_0 = 4.8 cm`) | Runout (Eqs. 3–4), height (Eqs. 6–7), duration `3.3 a^{1/2} ± 25%` (Eq. 17), `A_n ∈ [0.30, 0.44]` for `a > 2.8` (Eq. 11), plus `negctl` | `a=1.0, 1.5, 2.0, 3.0, 5.0, 7.0`, `negctl` **PASS** (7/8); `a=0.5` shallow 6-layer runout `0.458 < 0.510`, `t_∞ = 2.931 > 2.917` **FAIL** | **FAIL** |
| SPHERIC Test #2 3-D dam break on a box | [`bench_spheric_test2`](bench_spheric_test2/README.md) | Experimental benchmark (Kleefsman et al. 2005, *JCP* **206**:363–393; MARIN / SPHERIC Test 2) | `H1..H4` NRMSE `≤ 0.15/0.12×3`, `H2/H3/P1` arrival `±0.10 s`, `P1` 20 ms peak `9.85±35% kPa`, `P1/P3` NRMSE `≤ 0.25`, `ρ_max/ρ_0 ≤ 1.05`, mass drift `≤ 1e-6`, plus `negctl` | `H1..H4` NRMSE (`0.114/0.069/0.062/0.044` at `37 mm`), all arrivals, and `negctl` **PASS**; `P1/P3` ringing (`0.387/0.282`), `ρ_max=1.22`, mass drift `5.2–12.9%`, `fine` panic at `t=3.94 s` **FAIL** | **FAIL** |

See [`VERIFICATION.md`](VERIFICATION.md) for the paired `rest_state` equilibrium
gate (`4.735e-15 m/s`) and `column_collapse` MPI 1/2/4-rank invariance gate
(`0.000e+00 m` bit-exact).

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
| Hydrostatic gradient | `dp/dz` in `[0.7, 1.3] × (−ρg)` | ratio `0.9896` (`-14562.2` vs `-14715.0 Pa/m`) ✓ |
| Hydrostatic gradient regression floor | ratio `≥ 0.9800` (target `1.0`; raised from `0.8208`) | ratio `0.9896` ✓ |
| **No tensile instability** (Bui 2008) | `p_min ≥ −0.5% · ρgH` (`-3.31 Pa`, compressive everywhere) | `p_min = +43.98 Pa` (`p ∈ [43.98, 700.39] Pa`) ✓ |
| **No clumping / voids** (Bui 2008) | density spread `(ρ_max − ρ_min)/ρ < 2%` | `0.018%` ✓ |

The broad `[0.7, 1.3]` hydrostatic band is the external-reference validation
window; the tightened `0.9800` ratchet floor (raised from `0.8208` prior to
Adami boundary extrapolation and interior Marrone δ-SPH) guards against
numerical regression and should only move upward toward `1.0`. Because pressure
stays strictly positive (`+43.98 Pa` to `+700.39 Pa`) and density is tight to
`0.018%`, the Wendland C2 kernel/EOS combination does not trip tensile
instability here without artificial stress.

![hydrostatic column validation](hydrostatic_column/plots/hydrostatic_column_validation.svg)

Regenerated by `python3 examples/hydrostatic_column/sweep.py` (see also the
combined rest-state/hydrostatic figure in [`VERIFICATION.md`](VERIFICATION.md)).

**Honest weakness:** This checks static equilibrium and absence of tensile
clumping on a regular lattice; it does not test dynamic free-surface flow or
large plastic shear.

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
| Seated pressure-sinkage exponent | `n ∈ [0.824, 1.600]` | `n = 0.975` ✓ |
| Power-law fit quality | `R² ≥ 0.90` | `R² = 0.947` ✓ |
| Excess pressure rise | `≥ 500 Pa` | `1454.2 Pa` ✓ |
| Seated branch monotonicity | no drop larger than 2% sample-to-sample | PASS (83 samples) ✓ |
| Negative control (`zero_g`) | zero-gravity case must be rejected by the same oracle | REJECTED (`n = 0.690`, `R² = 0.342`, `rise = 84.8 Pa`, rc=1) ✓ |

![footpad pressure-sinkage validation](footpad/plots/footpad_bekker_validation.png)

**Honest weakness:** Validates the quasi-static seated loading branch only (not
dynamic touchdown transients), and depends on separating static frozen floors
(`is_boundary = 1.0`, Adami extrapolation) from driven rigid boundaries
(`is_boundary = 2.0`, continuity density + constitutive stress) plus interior
Marrone δ-SPH (`DELTA_SPH = 0.05`, explicit `grad_rho_valid` for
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

Re-run 2026-12-09 from unchanged `main` on `mini-1` (`Elizabeths-Mac-Mini`,
`arm64`, Darwin) with interior-only Marrone δ-SPH (`DELTA_SPH = 0.05`, explicit
`grad_rho_valid` for `det(B_i) > 0.75`), `AV = (0.08, 0.60)`, and
unrenormalized `velgrad`. Per-case metrics, exit codes and host:
[`column_collapse/plots/column_collapse_sweep_cases.csv`](column_collapse/plots/column_collapse_sweep_cases.csv).
`sweep.py` exits non-zero. An independent second run of the same sweep on `mini-2` (`Elizabeths-Mac-Mini-2`,
`arm64`) reproduced every per-case metric and exit code identically. Earlier revisions recorded `config_b` as `2.50`
PASS, `a=1` run-out `1.45` and `a=6` `7.10 / 1.48`; current `main` does not
reproduce those values.

| Case | Spacing / particles | Expectation | Run-out band | Measured run-out | Height band | Measured height | Result |
|---|---|---|---:|---:|---:|---:|---|
| `a=0.5` (`config_sweep_a0p5`) | 5.0 mm | accept | `[0.60, 1.10]` | `0.72` (`0.73` bin) | `[0.38, 0.62]` | `0.50` | **PASS** |
| `a=1` (`config_sweep_a1`) | 5.0 mm | accept | `[1.20, 2.20]` | `1.35` | `[0.75, 1.25]` | `0.69` | **FAIL** |
| `a=2` (`config_a`, coarse) | 5.0 mm, 300 | accept | `[2.40, 3.60]` | `2.50` | `[0.80, 1.70]` | `0.99` | **PASS** |
| `a=2` (`config_b`, medium) | 3.3 mm, 900 | accept | `[2.40, 3.60]` | `2.30` | `[0.80, 1.70]` | `0.94` | **FAIL** |
| `a=2` (`config_c`, fine) | 2.5 mm, 2400 | accept | `[2.40, 3.60]` | `3.30` | `[0.80, 1.70]` | `0.99` | **PASS** |
| `a=3` (`config_sweep_a3`) | 5.0 mm | accept | `[3.95, 4.78]` | `4.10` | `[0.95, 2.02]` | `1.17` | **PASS** |
| `a=6` (`config_sweep_a6`) | 5.0 mm | accept | `[6.27, 7.59]` | `7.50` | `[1.22, 2.66]` | `1.49` | **PASS** |
| `a=2 negctl` (`config_negctl`) | 5.0 mm, 300 | reject | `[2.40, 3.60]` | `-0.10` | `[0.80, 1.70]` | `2.00` | **PASS by rejection** |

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

1. **`a=1` deposit-height shortfall (`0.69` vs `[0.75, 1.25]`, FAIL):** The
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
3. **High `a` vs. continuum diagnostic:** At `a=6`, `dev_soil_sph` sits inside
   the Lube/Lajeunesse power-law envelope (`7.50` in `[6.27, 7.59]`, height
   `1.49` in `[1.22, 2.66]`), only `0.09` below the run-out upper edge,, below the separate LSP continuum line (`13.20`).
   Both references remain plotted.
4. **Resolved `a=3` / `a=6` δ-SPH edge misses:** Replacing the implicit
   `grad_rho != [0, 0, 0]` gate with the explicit forwarded SoA flag
   `SphAtom::grad_rho_valid` (`det(B_i) > 0.75`) and pairing `DELTA_SPH = 0.05`
   with `AV = (0.08, 0.60)` brought both `a=3` (`4.10` in `[3.95, 4.78]`) and
   `a=6` (`7.10` in `[6.27, 7.59]`, now `7.50` on current `main`) inside
   their experimental bands. The claim at the time that all three `a=2`
   resolutions also passed is not reproduced by current `main`; see item 5.
5. **`a=2` resolution study FAILS at the medium resolution (`config_b`,
   3.3 mm, 900 particles):** run-out `2.30 < 2.40` (height `0.94` in band),
   while the coarse `config_a` (5.0 mm, `2.50`) and fine `config_c` (2.5 mm,
   `3.30`) pass. The run-out is therefore not monotone in resolution
   (`2.50 → 2.30 → 3.30`), so this study does not demonstrate convergence of
   the `a=2` run-out. `config_b` exits non-zero and the band is not widened.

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

### Measured sweep (`mini-1` / `mini-2`, `aarch64-apple-darwin`)

| Case | `(L_∞ − L_0)/L_0` (band) | `H_∞/L_0` (band) | `t_∞/√(L_0/g)` (band) | `A_n` (`a > 2.8`: `[0.30, 0.44]`) | Result |
|---|---:|---:|---:|---:|---|
| `a=0.5` | `0.458` (`[0.510, 0.920]`) | `0.496` (`[0.425, 0.575]`) | `2.931` (`[1.750, 2.917]`) | `0.687` (diag) | **FAIL** |
| `a=1.0` | `1.125` (`[1.020, 1.840]`) | `0.878` (`[0.850, 1.150]`) | `3.503` (`[2.475, 4.125]`) | `0.537` (diag) | **PASS** |
| `a=1.5` | `1.875` (`[1.530, 2.760]`) | `1.072` (`[1.000, 1.488]`) | `3.860` (`[3.031, 5.052]`) | `0.494` (diag) | **PASS** |
| `a=2.0` | `2.542` (`[2.145, 3.747]`) | `1.212` (`[1.122, 1.669]`) | `4.146` (`[3.500, 5.834]`) | `0.475` (diag) | **PASS** |
| `a=3.0` | `3.875` (`[3.359, 5.263]`) | `1.470` (`[1.319, 1.963]`) | `5.004` (`[4.287, 7.145]`) | `0.426` | **PASS** |
| `a=5.0` | `5.625` (`[4.722, 7.398]`) | `1.832` (`[1.618, 2.408]`) | `6.076` (`[5.534, 9.224]`) | `0.419` | **PASS** |
| `a=7.0` | `6.875` (`[5.910, 9.258]`) | `2.120` (`[1.851, 2.755]`) | `6.648` (`[6.548, 10.914]`) | `0.429` | **PASS** |
| `a=2.0 neg` | `1.625` (`[2.145, 3.747]`) | `1.428` (`[1.122, 1.669]`) | `5.361` (`[3.500, 5.834]`) | `0.617` (diag) | **PASS (rejected)** |

Runout across `a = 1.0..7.0` tracks Lube Series A (`1.2 a`, `1.9 a^{2/3}`) to
within `1.1–6.3%` (`a = 3, 5, 7`: `3.875` vs `3.952`, `5.625` vs `5.556`,
`6.875` vs `6.953`). At `a = 7.0`, the `t = 83 ms` column top matches Lube's
free-fall height `h_f/L_0 = 6.30` (Fig. 14 inset), and all `a > 2.8` final
profiles collapse onto a universal curve with `A_n = 0.42–0.43`.

![Lube 2005 scaling and front kinematics](bench_lube2005_granular_collapse/plots/lube2005_scaling.png)

![Lube 2005 transient and self-similar profiles](bench_lube2005_granular_collapse/plots/lube2005_profiles.png)

![Lube 2005 a = 0.5 vertical-resolution study](bench_lube2005_granular_collapse/plots/lube2005_a0p5_resolution.png)

Regenerated by `python3 examples/bench_lube2005_granular_collapse/sweep.py`.

**Honest weakness:**
1. **`a = 0.5` shallow-column shortfall (FAIL):** At `L_0 = 4.8 cm` and
   `Δx = 4 mm`, `a = 0.5` has only 6 vertical fluid layers (`H_0 = 24 mm`),
   under-predicting runout (`0.458 < 0.510`) and slightly exceeding the `t_95`
   duration upper bound (`2.931 > 2.917`) while preserving exact central height
   (`0.496` vs `0.500`). The band is kept untouched and the miss stays **FAIL**.
   A matched vertical-resolution study (only `Δx` and a Courant-matched `dt`
   change; `mini-2`) gives runout `0.458 / 0.469 / 0.562` and `t_95/√(L_0/g)`
   `2.931 / 3.645 / 2.538` at `Δx = 4 / 3 / 2 mm` (6 / 8 / 12 layers): the
   12-layer rung **PASSES** all bands with no constitutive change, and a fixed
   2 mm toe threshold gives the same runouts, so the 6-layer miss is a
   resolution artefact, not evidence of a μ(I) runout deficit. It is **not
   converged**: the increments grow (`+0.011`, `+0.093`), the three-point
   Richardson fit has no solution, the extra runout at `Δx = 2 mm` sits in a
   single-particle-thick sheet, and `t_95` is non-monotone. A constitutive
   share of the remaining `0.562` vs Series A `0.600` gap is not excluded. The
   16-layer (`Δx = 1.5 mm`) rung is **WITHHELD** (time budget). See
   [`bench_lube2005_granular_collapse/README.md`](bench_lube2005_granular_collapse/README.md#a--05-matched-vertical-resolution-study-mini-2-aarch64-apple-darwin)
   and `plots/lube2005_a0p5_resolution.{csv,png}`.
2. **Periodic-`y` slab vs. 10 cm channel sidewalls:** Neglects Plexiglas/wood
   sidewall drag (which Lube Sec. IV.B notes is minimal during spreading for
   `a ≤ 8` but affects late-stage thin avalanching).
3. **Unmeasured μ(I) closures:** Lube et al. (2005) report `ρ_s`, `d`, and
   `θ_r`, not `μ_2` or `I_0`; those use standard GDR MiDi / Jop (2006) values.
4. **High-`a` arrest time and `A_n` bias:** `t_∞` (`t_95`) runs `11–24%` below
   `3.3 a^{1/2}` and `A_n ≈ 0.42–0.43` sits slightly above Lube's `0.37`,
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

### Measured sweep (`Elizabeths-Mac-Mini` / `Elizabeths-Mac-Mini-2`, `aarch64-apple-darwin`)

| Case | `H1, H2, H3, H4` NRMSE (`≤0.15, 0.12×3`) | `P1` arr. (`0.395±0.10 s`) | `P1` 20 ms peak (`9.85±35% kPa`) | `P1, P3` NRMSE (`≤0.25`) | `ρ_max/ρ_0` (`≤1.05`) | Mass drift (`≤1e-6`) | Verdict |
|---|---|---:|---:|---|---:|---:|---|
| `coarse_dx050` (`50 mm`, 4 ranks, `mini-2`, 413 s) | `0.098, 0.065, 0.067, 0.082` ✓ | `0.430 s` ✓ | `15.86 kPa` ✗ | `0.637, 0.418` ✗ | `1.147` ✗ | `5.16%` ✗ | **FAIL** |
| `medium_dx037` (`36.7 mm`, 6 ranks, `mini-2`, 892 s) | `0.114, 0.069, 0.062, 0.044` ✓ | `0.425 s` ✓ | `16.73 kPa` ✗ | `0.387, 0.282` ✗ | `1.216` ✗ | `12.90%` ✗ | **FAIL** |
| `fine_dx028` (`27.5 mm`, 6 ranks, `mini-1`, 1540 s) | ran to `t = 3.94 s` (step 17,900/27,273) | — | — | — | `1.152` (3.5 s) | `2.3%` (3.6 s) | **FAIL** (panic) |
| `negctl_zerog` (`50 mm`, `g_z=0`, 4 ranks, `mini-1`, 159 s) | `0.387, 0.347, 0.229, 0.506` | none | `0.00 kPa` | `0.640, 0.515` | `1.000` | `0.00%` | **PASS (rejected)** |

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

- **2026-12-07** (`7100d30` / `0fcd6ba`, `grass` `becbc61e`, `soil` `3c274b68`, hosts `Elizabeths-Mac-Mini-2` and `Elizabeths-Mac-Mini` / `aarch64-apple-darwin`, `rustc 1.100.1`):
  - Refreshed validation ledger after Adami boundary extrapolation, interior-only Marrone δ-SPH (`DELTA_SPH = 0.05`, explicit `grad_rho_valid` for `det(B_i) > 0.75`), `AV = (0.08, 0.60)`, static/driven boundary separation, and register Neumaier compensated summation.
  - `cargo test --release --workspace` (33 unit tests passed; 1 doc-test passed, 2 ignored), `cargo clippy --workspace --all-targets -- -D warnings` (PASS), and `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` (PASS).
  - Full validation run: **5/6 gates PASS, 1/6 honest FAIL**: `rest_state` (`4.735e-15 m/s`), `hydrostatic_column` (`ratio = 0.9896`, `p_min = +43.98 Pa`, `ρ spread = 0.018%`), `simple_shear_mu_i`, `footpad` (`n = 0.975`, `R² = 0.947`, `rise = 1454.2 Pa`; zero-g rejected), and `column_collapse` MPI 1/2/4-rank invariance (`0.000e+00 m` bit-exact) all PASS; `column_collapse` aspect sweep passes `a=0.5`, `a=2` (`a/b/c`), `a=3`, `a=6`, and `negctl`, leaving only `a=1` height (`0.69 < 0.75`) as an honest FAIL.
- **2026-12-07** (`grass` `becbc61e`, `soil` `3c274b68`, host `elizabeth-hpc` / `x86_64-unknown-linux-gnu`; fallback via `qsub -q build` while Macs were at disk capacity):
  - Updated `soil_sph_atom` insertion to SOIL's transactional `ParticleStore::push_default_local` facade with globally deterministic tags/counts and switched `.nlocal`/`.natoms` field reads to accessor methods.
  - All 31 workspace unit tests and 1 doc-test passed; every validation metric reproduced committed numbers with **zero numerical drift**.
  - Added and passed the `column_collapse` MPI 1/2/4-rank invariance gate (`profile_Linf = 0.000e+00 m`).
  - Re-ran the `defluidization` demo smoke check: `T: 0.0500 -> 6.4361e-8 m²/s²`, `mean rho: 1375 -> 1482.5 kg/m³` (`max rho = 1500.3`), `70%` contact-supported, `bed height: 0.050 -> 0.0439 m`, `max speed: 1.763e-3 m/s` (PASS; still a demo, not an external validation).
- **2026-12-09** (`main` at `8fdcea4`, sweep host `mini-1` = `Elizabeths-Mac-Mini` / `arm64` Darwin; MPI gate host `mini-1`):
  - Stale-evidence refresh of `column_collapse` only. `sweep.py` exits non-zero: `a=1` height `0.69 < 0.75` **FAIL** (run-out now `1.35`, was recorded `1.45`), `a=2` `config_b` run-out `2.30 < 2.40` **FAIL** (was recorded as `2.50` PASS), `a=6` `7.50 / 1.49` PASS (was recorded `7.10 / 1.48`); `a=0.5`, `config_a`, `config_c`, `a=3`, `negctl` unchanged and PASS. MPI 1/2/4-rank invariance still bit-exact PASS, with `max_speed = 8.118e-2`, `max_t = 5.635e-6` (was recorded `8.126e-2` / `5.609e-6`). No band changed. The 2026-12-07 entry above is superseded for these cases.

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
| coarse 25 mm, 4 ranks (`mini-2`, 1286 s) | −2.7 % / −0.03 s ✓ | −30.9 % ✗ / −0.05 s ✓ | −30.5 % ✗ | 0 / 3.9e-16 m ✓ | −1.07 % ✗ | FAIL |
| medium 16.7 mm, 8 ranks (`mini-1`, 4183 s) | −2.7 % / −0.02 s ✓ | −37.8 % ✗ / −0.02 s ✓ | −24.6 % ✓ | 0 / 3.9e-16 m ✓ | −0.98 % ✓ | FAIL |
| fine 12.5 mm, 10 ranks (`elizabeth-hpc`, `x86_64-linux`, 5940 s) | −3.8 % / −0.02 s ✓ | −51.0 % ✗ / −0.03 s ✓ | −28.0 % ✗ | 0 / 3.9e-16 m ✓ | −0.85 % ✓ | FAIL |
| still water 25 mm, 2 ranks (`mini-1`, 2354 s) | 4.2 % of wave response ✓ | 11.9 % ✗ | 3.5 % ✓ | 0 ✓ | — | FAIL |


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

## Open Inlet/Outlet Buffers (Tafuni et al. 2018) — `bench_open_channel_poiseuille`, `bench_cylinder_re100`

**Capability:** `soil_sph_physics::SphOpenBoundaryPlugin` — DualSPHysics-style
open boundaries after Tafuni, Domínguez, Vacondio & Crespo (2018), *CMAME*
**342**:604–624, DOI 10.1016/j.cma.2018.08.004. Inlet/outlet buffer zones
take velocity and pressure either prescribed or extrapolated from mirrored
ghost nodes (1st-order MLS), and spawn and remove particles dynamically.
Runs on the Newtonian WCSPH law (Tait EOS, Marrone δ-SPH, Morris viscosity,
Adami walls). Spawned tags and counts are globally deterministic.

All numbers below come from `Elizabeths-Mac-Mini-2` (`aarch64-apple-darwin`,
`rustc 1.100.1`), 2026-12-09, after rebasing on `main` `82407e9`.

| Gate | Evidence tier | Pass band (a priori) | Measured | Verdict |
|---|---|---|---|---|
| [`bench_open_channel_poiseuille`](bench_open_channel_poiseuille/README.md), `H/Δ = 10` | Analytical (plane Poiseuille, `g = 0`, pressure-driven only through the open buffers) | velocity rel. L2 `< 5 %`, `dp/dx` within `10 %` of `−8μU/H² = −120 Pa/m`, transverse `< 5 % U_max`, ≥ 30 spawned and removed | L2 `1.82 %`, `dp/dx = −118.44` (`1.30 %`), transverse `3.8e-5`, 64 / 56 | **PASS** |
| same, `H/Δ = 16` | Analytical | same | L2 `1.93 %`, `dp/dx = −122.20` (`1.83 %`), 156 / 144 | **PASS** |
| same, negctl (3× μ, compared against the nominal solution) | Must be rejected | band must fail | `dp/dx = −350.07` (`192 %`) → rejected | **PASS** |
| Poiseuille 1/2/4-rank MPI invariance (`mpi_invariance.py`) | Parallel verification | bit-exact L2, `dp/dx`, KE, spawn/remove counts | all diffs `0.000e+00`, 64 / 56 on every layout | **PASS** |
| [`bench_cylinder_re100`](bench_cylinder_re100/README.md) first submission, `D/Δx = 16`, 10 D periodic, raw `C_L`, 4 ranks | Cross-code: Tafuni (2018) Table 1 St `0.177`; Liu (1998) `C_D 1.35`, St `0.165`; Calhoun (2002) `C_D 1.33`, St `0.175` | `C_D ∈ [1.20, 1.65]`, St `∈ [0.145, 0.185]`, `C_L,rms ≥ 0.05`, ≥ 3 cycles | `C_D = 1.668`; mean-crossing St `4.45` (noise); diagnostic FFT peak in `0.05–0.5` at St `0.162` (amplitude 0.089 vs ref 0.24–0.34); 184 320 spawned / 184 378 removed | **FAIL** |
| `bench_cylinder_re100`, `D/Δx = 24` (`config_d24.toml`, 8 ranks) | Resolution check | same | 3.3 steps/s on a shared Mac → ≈ 4.5 h for 54 000 steps; stopped at step 4 000 | **WITHHELD** |
| `bench_cylinder_re100` **resubmission gate** `h20`: `D/Δx = 16`, 20 D periodic, 8 ranks, `C_L` low-passed at St `0.5` (protocol committed before the run) | Cross-code, as above | same bands; low-passed St FFT peak within `10 %` of mean-crossing St | `C_D = 1.637` (`+21 %` vs Liu; `0.013` under the ceiling, std/√N ≈ `0.017`); St `0.154` (FFT `0.162`); low-passed `C_L` rms `0.078`, amplitude `0.18` vs ref `0.24–0.34`; 5 cycles; 368 640 spawned / 368 367 removed. mini-1 (`arm64-Darwin`), wall 5784 s | **PASS (marginal)** |
| `bench_cylinder_re100` `d12h20`: `D/Δx = 12`, 20 D, 8 ranks | Resolution point (reported, not gated) | same | `C_D = 1.640`; St `0.168` (FFT `0.162`); `C_L` rms `0.064`; 6 cycles. mini-2 | PASS (reported) |
| `bench_cylinder_re100` `d24h20`: `D/Δx = 24`, 20 D, 12 ranks | Resolution point | same | never got a Mac slot | **WITHHELD** |

**Where these tests are weak.**

- The Poiseuille case runs at Re = 1 on a short channel (`L = 4H`, 2 500 to
  4 000 steps). It does not converge with resolution: L2 goes from 1.82 % to
  1.93 % between `H/Δ = 10` and `16`. The remaining error is a floor (WCSPH
  density variation of 2 %, wall and buffer treatment), not discretisation
  error, so the gate shows the buffers impose the correct pressure drop
  without showing an order of accuracy. MPI invariance uses only the
  coarse case, with a 1-D `x` decomposition.
- The cylinder case is the stronger test of the buffers (368 k particles
  through the 20 D gate run, count steady) and its wake meanders visibly.
  The first submission failed because the boundary-particle force is
  dominated by St ≈ 3–5 WCSPH pressure noise. The resubmission passes only
  under a lift low-pass filter that was introduced in response to that
  failure (it was committed before any resubmission output was read).
  Drag passes by `0.013`, which is less than its standard error, sits
  `~21 %` above the references, and does not move with resolution
  (`D/Δx = 12 → 16`: `1.640 → 1.637`) or with doubled periodic height
  (`1.668 → 1.637`). Shedding amplitude is about half the reference. All
  of this is consistent with `Re_h = U h/ν ≈ 8` (Tafuni ran ≈ 1.5). Treat
  this as evidence that the buffers support a shedding wake at the right
  frequency, not as a validated drag prediction.
- Tafuni (2018) gives no Re = 100 `C_D` in the text (only 2.29 at Re = 20 and
  1.46 at Re = 200). The Re = 100 drag references (Liu, Calhoun) come from
  secondary comparison tables (arXiv:2010.01702, arXiv:2206.06495), not the
  primary papers.
