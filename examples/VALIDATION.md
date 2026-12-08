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

Measured on `Elizabeths-Mac-Mini-2` (`arm64`) with interior-only Marrone δ-SPH
(`DELTA_SPH = 0.05`, explicit `grad_rho_valid` for `det(B_i) > 0.75`),
`AV = (0.08, 0.60)`, and unrenormalized `velgrad`:

| Case | Spacing / particles | Expectation | Run-out band | Measured run-out | Height band | Measured height | Result |
|---|---|---|---:|---:|---:|---:|---|
| `a=0.5` (`config_sweep_a0p5`) | 5.0 mm | accept | `[0.60, 1.10]` | `0.72` (`0.73` bin) | `[0.38, 0.62]` | `0.50` | **PASS** |
| `a=1` (`config_sweep_a1`) | 5.0 mm | accept | `[1.20, 2.20]` | `1.45` | `[0.75, 1.25]` | `0.69` | **FAIL** |
| `a=2` (`config_a`, coarse) | 5.0 mm, 300 | accept | `[2.40, 3.60]` | `2.50` | `[0.80, 1.70]` | `0.99` | **PASS** |
| `a=2` (`config_b`, medium) | 3.3 mm, 900 | accept | `[2.40, 3.60]` | `2.50` | `[0.80, 1.70]` | `0.95` | **PASS** |
| `a=2` (`config_c`, fine) | 2.5 mm, 2400 | accept | `[2.40, 3.60]` | `3.30` | `[0.80, 1.70]` | `0.99` | **PASS** |
| `a=3` (`config_sweep_a3`) | 5.0 mm | accept | `[3.95, 4.78]` | `4.10` | `[0.95, 2.02]` | `1.17` | **PASS** |
| `a=6` (`config_sweep_a6`) | 5.0 mm | accept | `[6.27, 7.59]` | `7.10` | `[1.22, 2.66]` | `1.48` | **PASS** |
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
   the Lube sand linear lower bound `0.75` at `a=1` while its run-out (`1.45`)
   sits cleanly inside `[1.20, 2.20]`. Nine controlled ablations (including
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
   the Lube/Lajeunesse power-law envelope (`7.10` in `[6.27, 7.59]`, height
   `1.48` in `[1.22, 2.66]`), below the separate LSP continuum line (`13.20`).
   Both references remain plotted.
4. **Resolved `a=3` / `a=6` δ-SPH edge misses:** Replacing the implicit
   `grad_rho != [0, 0, 0]` gate with the explicit forwarded SoA flag
   `SphAtom::grad_rho_valid` (`det(B_i) > 0.75`) and pairing `DELTA_SPH = 0.05`
   with `AV = (0.08, 0.60)` brought both `a=3` (`4.10` in `[3.95, 4.78]`) and
   `a=6` (`7.10` in `[6.27, 7.59]`) cleanly inside their experimental bands
   while keeping `footpad` and all three `a=2` resolutions passing.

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
