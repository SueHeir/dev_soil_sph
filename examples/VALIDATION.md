# dev_soil_sph Scientific Validation

This document is restricted to physical/scientific validation: comparison of a
dev_soil_sph simulation against an **analytical** result, an **experimental or
empirical** reference, a **published** simulation, or **another solver**.

Numerical convergence, reproducibility, MPI correctness, API contracts, and the
build/CI gate are tracked separately in [`VERIFICATION.md`](VERIFICATION.md).
`validation/manifest.toml` remains the declarative membership list (which
examples are validations, which are demos) and
[`validation/README.md`](../validation/README.md) the long-form rationale; this
file is the evidence ledger in DIRT's format.

The intent is to be useful *and* honest. Each entry states its evidence tier,
its reference, its pass band, the current result **and how that result was
obtained**, then says plainly where the check is weak — an idealization, an
empirical fit with fitted constants, a band so wide it cannot discriminate, a
check that is really *self-consistent* (confirming the model returns its own
input), or a regime that is never reached.

> **This is a dev-tier repository.** `DISCLAIMER.md` records that the code was
> written by AI assistants and has not been line-by-line reviewed by its owner.
> Nothing in this ledger should be read as production qualification.

**Provenance convention.** Every result below is marked **run** (executed on
2026-11-28 in this worktree, exit code captured directly) or **committed**
(read out of a checked-in figure, CSV, or README without re-execution).

**Evidence tiers** (decreasing strength):

| Tier | Meaning | Entries here |
|---|---|---|
| *Experimental* | A laboratory measurement published with its own scatter | `column_collapse` |
| *Published law / empirical correlation* | A functional form or scaling exponent whose constants were themselves fitted to data | `simple_shear_mu_i`, `footpad`, Haff and Bagnold law-shape checks |
| *Analytical* | A closed-form reference for the posed problem | `hydrostatic_column` gradient |
| *Published failure-mode criterion* | A qualitative signature a correct code must show, taken from a paper | `hydrostatic_column` tensile stability (Bui 2008) |
| *Cross-code* | Agreement with another solver — tests implementation consistency, not physical reality | `footpad` vs DIRT DEM |
| *Self-consistent* | Confirms the model reproduces a law it was given; not independent evidence | most of `simple_shear_mu_i`, all of `rest_state`, the KT demos |

**The honest summary, up front.** dev_soil_sph has exactly **one** validation
against a laboratory experiment (`column_collapse`), and it currently **FAILS**
at three of its five aspect ratios. Its one cross-code comparison (`footpad`)
is against a sibling benchmark that DIRT's own ledger labels *diagnostic, not
quantitative validation*. Its μ(I) gate recovers constants that were fed into
the same material, so it is a return-map inversion check wearing a citation.
Nothing is validated against another SPH code, against a non-Lagrangian
continuum solver, or against any lunar/regolith measurement — and the
granular-temperature branch (the whole point of the de-fluidization physics)
has no external reference at all. Those are enumerated and ranked in
[Missing validation](#missing-validation).

**The gates have caught real misses.** `column_collapse` is red and stays red:
it under-runs the experimental band at `a = 0.5, 1` and over-runs it at `a = 6`.
`validation/run.sh` exits non-zero and CI is correspondingly red on `main`
(verified: run `42452949295`, *Run validation script* step failed). Recording
that honestly is the point — the band was not widened to make it green.

---

# Tier 1 — Constitutive element tests (one material point, no SPH)

The strongest-conditioned tests in the repo: deterministic, cheap, and compared
to closed forms. They are also where the self-consistency problem bites hardest,
because the reference law and the implemented law are the same equations.

## `simple_shear_mu_i` — μ(I) flow-law recovery

An isolation test of the Dunatunga-Kamrin / μ(I) Drucker-Prager return map
(`sph_constitutive::update_stress`) with no SPH neighbours, no `App`, and no
substrate. For a log-spaced sweep of inertial numbers `I ∈ [2e-3, 0.8]` it fixes
`ρ = 1600 kg/m³` (so `p` is well defined), chooses `γ̇ = I√p/(d√ρ_s)`, drives the
update to steady state, reads `μ = τ̄/p`, then fits the three-parameter Jop form
`μ(I) = μ_s + (μ_2−μ_s)·I/(I+I_0)` by Levenberg-Marquardt with an
initial guess taken from the data rather than from the target.

| Property | Value |
|---|---|
| Evidence tier | **Published law**, numerically *self-consistent* |
| Reference | Jop, Forterre & Pouliquen (2006), *Nature* **441**:727, DOI [10.1038/nature04801](https://doi.org/10.1038/nature04801) — glass-bead constants `μ_s = 0.38 (≈tan 20.9°)`, `μ_2 = 0.64 (≈tan 32.6°)`, `I_0 = 0.28`; GDR MiDi (2004), *EPJE* **14**:341 for the inertial-number rheology |
| Pass band | fitted `(μ_s, μ_2, I_0)` each within **2 %** of `(0.380, 0.640, 0.280)`; every swept point within `5e-3` in stress ratio; fit RMS residual `≤ 2e-3`; I-collapse (same `I` from 4× higher pressure) within `5e-3` |
| Current result | **PASS** — **run** 2026-11-28, `cargo run --release --example simple_shear_mu_i`, exit `0`, all six checks green (`μ_s | μ_2 | I_0 | RMS | max-point | I-collapse`). Measured in that run: fitted `μ_s = 0.38001`, `μ_2 = 0.63985`, `I_0 = 0.28042` against the target `(0.38000, 0.64000, 0.28000)`; RMS residual `5.17e-6`; max pointwise residual `1.85e-4` (at `I = 0.562`); I-collapse at `I = 0.1` gave `μ = 0.448315` at `p = 2.50e5 Pa` vs `0.446698` at `p = 1.00e6 Pa`, `|Δ| = 1.62e-3` |
| Where it is weak | **This is a self-consistency check with a citation attached.** The target constants are the material's own `MaterialParams::glass_beads_v0` inputs, so the test asks whether the return map, driven in homogeneous shear, inverts the μ(I) law it was constructed from. It does — to 0.1 %, a ≳20× margin on a 2 % band, which is the signature of a check that cannot fail for the right reasons. It is *not* evidence that glass beads obey these constants (Jop et al. established that), nor that the SPH solver reproduces μ(I) once discretization, free surfaces, and neighbour noise are involved. The I-collapse bound (`5e-3`) is the only part sized to a named artifact — the return map's weak `G/p` dependence. Independent validation of this rheology requires a flow the constants were *not* fitted in; that is what `column_collapse` attempts. |

![μ(I) recovery](simple_shear_mu_i/plots/mu_i_recovery.png)

*Measured return-map stress ratios against the Jop/GDR MiDi target curve, with
the `5e-3` pointwise residual band and the ±2 % parameter band. Committed
figure, regenerated by `simple_shear_mu_i/sweep.py`.*

The same property is asserted at unit-test level by
`sph_constitutive::tests::pure_shear_steady_state_gives_mu_of_i` (steady
`τ̄/p → μ(I)` for an imposed `I`) and bounded above by
`plastic_caps_stress_at_yield_surface`. Both **run**, `cargo test --workspace`
exit `0`. Same self-consistency caveat applies.

## Haff's law and the Bagnold scaling (kinetic-theory branch)

The collisional branch's two canonical published laws are checked at element
level in `crates/sph_constitutive/src/tests.rs`, and demonstrated end-to-end by
the `haff_cooling` and `shear_heating` examples — which
`validation/manifest.toml` deliberately classifies as **demos, not
validations**. That classification is correct and this ledger keeps it.

| Check | Tier | Reference | Pass band | Current result |
|---|---|---|---|---|
| `homogeneous_cooling_follows_haff_law` (unit) | Analytical, *self-consistent* | Haff (1983), *JFM* **134**:401 — `T(t) = T₀/(1 + t/τ)²` | numeric vs analytic rel. err `< 1e-2` over ~3τ at `Φ = 0.4` | **PASS** — run, exit `0` |
| `steady_shear_gives_bagnold_temperature` (unit) | Published scaling law | Bagnold (1954) `T ∝ γ̇²`; production-dissipation balance | `T(2γ̇)/T(γ̇) = 4 ± 0.2`; balance residual `< 1 %` of production | **PASS** — run, exit `0` |
| `haff_cooling` (example) | Analytical, *self-consistent* | same Haff solution | mean `T` vs analytic rel. err `< 0.05`; bed must stay at rest, max speed `< 1e-3 m/s` | **PASS** — run 2026-11-28, exit `0`: at `t = 2.05 τ` mean `T = 1.0737e-3` vs Haff `1.0777e-3 m²/s²`, rel. err `0.004`; max speed `3.0e-18 m/s` |
| `shear_heating` (example) | Published scaling law, *self-consistent* | Bagnold steady state under Lees-Edwards shear (`soil_deform`, the same rig as the DEM LEBC) | imposed shear recovered to `|L_xy/γ̇ − 1| < 0.25`; `T` vs bisected steady value rel. err `< 0.20` | **PASS** — run 2026-11-28, exit `0`: measured `L_xy = 48.94` of imposed `50.0 1/s` (2.1 % low); `T = 3.2920e-4` vs Bagnold `3.4242e-4 m²/s²`, rel. err `0.039` |

**Where these are weak.** In all four, the dissipation coefficient `A` (and the
production and cooling rates) come from **the same formula the code uses**; the
analytic curve is then exact for that material by construction. So these verify
that the time integration of `dT/dt` is accurate and that the SPH field plumbing
delivers `T` — genuinely useful — but they cannot detect a wrong closure. The
tolerances are also loose where it matters: `shear_heating` accepts a 25 % error
in the *imposed* shear rate and 20 % in `T`, and the Bagnold ratio band (`4 ± 0.2`,
5 %) asserts only the exponent, which holds for any prefactor. A real validation
needs DIRT's `bench_sphere_haff_cooling` cooling curve (DEM + LAMMPS at matched
`e`, `Φ`, `d`) or the `bench_lebc_shear` kinetic-theory stress sweep as the
oracle. Neither comparison exists. Ranked in [Missing validation](#missing-validation).

---

# Tier 2 — SPH field tests against closed forms

## `hydrostatic_column` + `rest_state` — hydrostatic equilibrium and tensile stability

A granular-SPH column settles under gravity onto frozen boundary layers,
periodic in `x,y`. At rest the pressure must rise linearly with depth at
`dp/dz = −ρg`, stay compressive from the free surface to the base, and keep a
tight density field. `rest_state` is the paired zero-gravity limit: a uniform
lattice in a fully periodic box, where `Σⱼ ∇Wᵢⱼ = 0` should hold the block still.
`validation/manifest.toml` treats the pair as one validation, `hydrostatic_rest`.

| Property | Value |
|---|---|
| Evidence tier | **Analytical** (gradient) + **published failure-mode criterion** (Bui) + *self-consistent* (rest state) |
| Reference | Hydrostatic equilibrium `dp/dz = −ρg` with `ρ = 1500 kg/m³`, `g = 9.81 m/s²`. Bui, Fukagawa, Sako & Ohno (2008), *IJNAMG* **32**:1537, DOI [10.1002/nag.688](https://doi.org/10.1002/nag.688) for the SPH tensile instability, which "may result in unrealistic fracture and particles clustering … when the material is in tension" |
| Pass band | gradient ratio `dp/dz / (−ρg) ∈ [0.7, 1.3]`; regression floor `≥ 0.8208`; no tension `p_min ≥ −0.5 % · ρgH`; no clumping, density spread `< 2 %`; rest-state max speed `< 1e-2 m/s` |
| Current result | **PASS** — **run** 2026-11-28, both exit `0`. Measured in that run: `dp/dz = −12078.8 Pa/m` against `−ρg = −14715.0 Pa/m`, ratio `0.8208`; `p ∈ [8.21, 596.29] Pa` against the `−3.31 Pa` tension limit; density spread `0.016 %`; max fluid speed `4.637e-4 m/s`; `rest_state` max speed `1.422e-15 m/s` over 1000 particles with density range `[1515.0000, 1515.0000] kg/m³`. These reproduce the committed values exactly |
| Where it is weak | **The `[0.7, 1.3]` band is wide enough to pass a solver that is 18 % wrong, and that is exactly what it is doing.** The measured gradient is `0.8208 × (−ρg)`: the SPH pressure gradient under-predicts hydrostatic by ~18 %, which is a real discretization error at the free surface and the frozen boundary, not noise. The repo is candid about this — `hydrostatic_column` also asserts a ratchet floor at `0.8208` so the error cannot grow — but the external *validation* window remains broad enough that the check mostly says "the sign and order of magnitude are right". The Bui checks are **sign and spread criteria**, not a quantitative comparison with Bui's figures: they confirm this problem does not trip the tensile instability (so no artificial-stress term is needed *here*), and nothing more; a problem in genuine tension would be the real test and none exists. `rest_state` has no external reference at all — zero is the answer the discrete operator gives by symmetry, so it is a numerical-consistency check (see [`VERIFICATION.md`](VERIFICATION.md)), reported here only because the manifest pairs it. |

![hydrostatic column validation](hydrostatic_column/plots/hydrostatic_column_validation.svg)

*Pressure slab means against the `−ρg` reference, the `0.7–1.3` gradient band,
the regression floor, and the tensile/density limits. Committed figure,
regenerated by `hydrostatic_column/sweep.py` during the 2026-11-28 run.*

![rest-state and hydrostatic validation](rest_state/plots/rest_hydrostatic_validation.png)

*Left: periodic rest-state max speed against the zero reference and the `1e-2 m/s`
pass line. Right: `dp/dz / (−ρg)` against target, external band, and regression
floor. Committed figure, regenerated by `rest_state/sweep.py`.*

---

# Tier 3 — Bulk granular phenomena against experiment

## `column_collapse` — granular column run-out and deposit height

The canonical μ(I) validation, and the only entry in this repo compared against
a laboratory measurement. A dense 2-D column of half-width `L0` slumps under
gravity onto a frozen floor and spreads into a deposit; the normalized run-out
and final height are measured from the emitted deposit profile across aspect
ratios `a = H0/L0 ∈ {0.5, 1, 2, 3, 6}`.

| Property | Value |
|---|---|
| Evidence tier | **Experimental** (strongest in the repo), with a published continuum simulation plotted as a separate diagnostic |
| Reference | Lube et al. (2005), *PRE* **72**:041301 (sand, rice, sugar) and Lajeunesse et al. (2005) (glass beads), consolidated by Lagrée, Staron & Popinet (2011), *JFM* **686**:378, DOI [10.1017/jfm.2011.335](https://doi.org/10.1017/jfm.2011.335), Eqs. (3.1)-(3.2): `(L∞−L0)/L0 ≃ λ₁a` for `a < a₀`, `≃ λ₂a^α` with `α ≈ 2/3` above. Lube `λ₁ = 1.2, λ₂ = 1.9`; Lajeunesse `λ₁ = 1.8, λ₂ = 2.3`; LSP's own μ(I) Gerris continuum `λ₁ = 2.2` |
| Pass band | run-out: `a = 2` fixed at `[2.40, 3.60]`; `a < 2` the Lube-Lajeunesse envelope `[1.2a, 2.2a]`; `a > 2` the experimental power-law envelope `[1.9a^(2/3), 2.3a^(2/3)]`. Height: `a = 2` fixed at `[0.80, 1.70]`; `a < 2` `[0.75a, 1.25a]`; `a > 2` `[0.65a^0.35, 1.30a^0.40]`. Plus arrest (`max speed < 1 m/s`) and boundedness (`T < 1`) |
| Current result | **FAIL** — `validation/run.sh` exit `1` (**run** 2026-11-28; the three failing cases each exited `1` individually, and the sweep driver printed `CHECKS FAILED: positive cases outside their external-reference bands`). The run regenerated `plots/column_collapse_results.csv` byte-identically to the committed copy, so these are both the committed and the freshly measured values: |

| Case | Expectation | Run-out band | Measured | Height band | Measured | Result |
|---|---|---:|---:|---:|---:|---|
| `a = 0.5` | accept | `[0.60, 1.10]` | `0.10` | `[0.38, 0.62]` | `0.45` | **FAIL** |
| `a = 1` | accept | `[1.20, 2.20]` | `0.90` | `[0.75, 1.25]` | `0.83` | **FAIL** |
| `a = 2` | accept | `[2.40, 3.60]` | `2.50` | `[0.80, 1.70]` | `1.49` | PASS |
| `a = 3` | accept | `[3.95, 4.78]` | `4.10` | `[0.95, 2.02]` | `1.82` | PASS |
| `a = 6` | accept | `[6.27, 7.59]` | `8.70` | `[1.22, 2.66]` | `2.19` | **FAIL** |
| `a = 2` negative control | **reject** | `[2.40, 3.60]` | `−0.10` | `[0.80, 1.70]` | `1.90` | PASS by rejection |

![column-collapse measured vs reference bands](column_collapse/plots/column_collapse_reference_bands.png)

*Measured run-out and height against the Lube/Lajeunesse experimental bands,
with the red positive misses and the rejected negative control both visible.
Committed figure, regenerated from the 2026-11-28 run.*

**Where it is weak, and where it is strong.** This is the repo's one real
experimental comparison, and it is **failing** — the shallow columns under-run
by `0.50 L0` (`a = 0.5`) and `0.30 L0` (`a = 1`), the tall column over-runs the
experimental upper bound by `1.11 L0` at `a = 6`, while still falling `4.50 L0`
short of LSP's own continuum line (`2.2a = 13.20`). The red is kept visible in
the figure, the CSV, and the exit code; the bands were not widened. That makes
the *shape* of the failure informative: dev_soil_sph is too stiff at low aspect
ratio and too mobile at high aspect ratio, which is the signature of a
free-surface/dilute-front discretization problem — and `docs/physics-design.md`
§8 item 3 predicted exactly a "known ~10 % runout under-spread at the dilute front".
The honest limitations of the comparison itself: `a = 2` sits at the
experimental transition `a₀`, so its band is genuinely wide (material scatter
across sand/rice/sugar/beads *and* two regimes); the measured run-out is
quantized at `0.05 L0` by the profile binning; LSP's continuum prediction is
plotted but correctly never used to enlarge an experimental band; and no
digitized per-experiment scatter is used, only the published fit coefficients.
There is **no cross-code comparison** — DIRT's own `bench_column_collapse` is
WITHHELD for unmatched initial beds, so the obvious DEM-vs-SPH comparison on
this problem is currently unavailable from either side.

The falsifiability machinery for this gate (the over-frictional negative control
and the vacuity guard) is verification of the harness, not physics evidence, and
is documented in [`VERIFICATION.md`](VERIFICATION.md#gate-falsifiability-negative-controls).

## `footpad` — shallow-plate pressure-sinkage (bearing)

A frozen three-layer SPH plate is driven into a granular bed while the vertical
reaction force is recorded against sinkage. The Rust binary checks only the
moving-boundary mechanics (the plate penetrates, the bed pushes up, the force
grows, the run stays bounded). The external comparison is in
`footpad/sweep.py`: it discards the first 2 mm as contact seating, fits the
seated loading branch to the Bekker/Wong form `p = (k_c/b + k_φ) zⁿ`, and gates
the exponent against the range measured by DIRT's independent DEM
`bench_plate_sinkage`.

| Property | Value |
|---|---|
| Evidence tier | **Empirical correlation** + **cross-code** (within the same stack) |
| Reference | Bekker, *Theory of Land Locomotion* (1956) and *Introduction to Terrain-Vehicle Systems* (1969); Wong, *Theory of Ground Vehicles*, 4th ed. (2008) Ch. 2. Exponent oracle: `footpad/data/dirt_bekker_reference.csv`, four DIRT DEM cases with fitted `n ∈ {1.074, 1.169, 1.415, 1.484}` |
| Pass band | `n ∈ [0.824, 1.600]` (the DIRT DEM case range widened by `0.25` and clipped to the granular-soil Bekker window `[0.4, 1.6]`); `R² ≥ 0.90`; excess pressure rise `≥ 500 Pa`; seated branch nearly monotone (no sample-to-sample drop `> 2 %`); the zero-gravity control must be **rejected** by the same oracle |
| Current result | **PASS** — **run** 2026-11-28 via `validation/run.sh` (`footpad/sweep.py`, exit `0`) and the binary directly (exit `0`; 72 plate particles, final sinkage `0.0090 m`, bed reaction `2.937 N` rising from `~1.988 N` early to `~2.916 N` late). Oracle output from that run: `n = 0.957`, `R² = 0.960`, rise `1577.2 Pa` over 86 seated samples, against the DIRT DEM `n` range `1.074–1.484` and gate `0.824–1.600`; zero-g control `n = 0.442`, `R² = 0.197`, `accepted = False`, **rejected** as required. `data/validation_summary.csv` regenerated byte-identically to the committed copy |
| Where it is weak | **The oracle is weaker than it looks, on three counts.** (1) DIRT's `bench_plate_sinkage` — the source of the exponent range — is labelled in DIRT's own ledger as *"diagnostic, not quantitative validation"*, with an unresolved deep-sinkage departure and no soil-specific parameter claim. Gating against it is cross-code consistency within one stack, not an independent physical reference. (2) Bekker's relation is itself a **fitted soil correlation**; only the exponent's *order* is being compared, never `k_c`, `k_φ`, or a prefactor. (3) The band is nearly a factor of two wide (`0.824–1.600`) and the measurement lands at `0.957`, comfortably mid-band — so almost any model producing a monotone power-law bearing response with an exponent near 1 would pass. The negative control's rejection is unambiguous (`R² = 0.197`) but also trivial: with gravity off there is no bed load at all. The first-2 mm seating exclusion and the binary's monotone/growing checks are self-consistency machinery, explicitly not the oracle. This validates the quasi-static seated loading branch, not the touchdown transient, and claims nothing about lunar regolith. |

![footpad pressure-sinkage validation](footpad/plots/footpad_bekker_validation.png)

*Seated SPH pressure-sinkage branch against the Bekker/DIRT DEM exponent gate,
with the rejected zero-gravity control. Committed figure, regenerated by
`footpad/sweep.py` during the 2026-11-28 run.*

---

# Not scientific validation

These examples run, self-check, and exit non-zero on failure, but recover **no
independent reference**. `validation/manifest.toml` classifies them as demos and
this ledger agrees. Their operator-level evidence is recorded in
[`VERIFICATION.md`](VERIFICATION.md); their law-shape content, where they have
any, is in [Tier 1](#haffs-law-and-the-bagnold-scaling-kinetic-theory-branch) above.

| Example | What it shows | Pass band | Current result | Why it is not validation |
|---|---|---|---|---|
| `haff_cooling` | granular-`T` decay in a dilute gas (`Φ = 0.4`), bed at rest | rel. err `< 0.05` vs the analytic Haff curve built from **this material's own** `A`; max speed `< 1e-3 m/s` | **PASS**, rel. err `0.004`, max speed `3.0e-18 m/s` — run, exit `0` | the reference is the code's own cooling-rate formula integrated exactly |
| `shear_heating` | KT shear production under Lees-Edwards shear → Bagnold steady `T` | `|L_xy/γ̇ − 1| < 0.25`; `T` rel. err `< 0.20` vs the bisected balance of **this model's** production and cooling | **PASS**, `L_xy = 48.94/50.0`, `T` rel. err `0.039` — run, exit `0` | same closure on both sides; tolerances are loose (25 %/20 %) |
| `conduction_test` | SPH Laplacian for `∇·(κ∇T)` on an imposed sinusoid | least-squares slope of `lap_t` vs `(T−T₀)` within `20 %` of `−κ(T₀)k²` | **PASS**, measured `−3.8348e3` vs analytical `−3.9997e3`, rel. err `0.041` (720 particles, `k = 125.7 1/m`) — run, exit `0` | an operator unit check against its own analytic form; a 20 % band on a discretization check (see [`VERIFICATION.md`](VERIFICATION.md#sph-operator-consistency-conduction_test)) |
| `defluidization` | KT → contact-stress hand-off as a hot dilated bed cools and consolidates past `ρ_c` | `T < 0.3 T₀`; `ρ̄ > ρ₀` and `ρ_max ≥ ρ_c`; max speed `< 2 m/s` | **PASS**, `T 0.05 → 6.44e-8 m²/s²`, `ρ̄ 1375 → 1482.5`, `ρ_max 1500.3 kg/m³`, 70 % of the bed contact-supported, max speed `1.763e-3 m/s` — run, exit `0` | qualitative signature only, no oracle; load-bearing seed for the SPH-CFD plume-surface coupling (`dev_couple_sph_cfd`), kept for that reason |

---

## Summary table

| Entry | Reference | Tier | Pass band | Result (how obtained) | Main gap |
|---|---|---|---|---|---|
| `simple_shear_mu_i` | Jop/Forterre/Pouliquen 2006; GDR MiDi 2004 | published law, *self-consistent* | `(μ_s, μ_2, I_0)` within 2 %; points `≤5e-3`; RMS `≤2e-3`; I-collapse `≤5e-3` | **PASS**, `0.38001 / 0.63985 / 0.28042`, RMS `5.17e-6` (run, exit 0) | target constants are the model's own inputs; return-map inversion, not independent rheology |
| `hydrostatic_column` + `rest_state` | `dp/dz = −ρg`; Bui et al. 2008 tensile instability | analytical + published criterion | ratio `∈[0.7,1.3]`, floor `≥0.8208`; `p_min ≥ −0.5 %ρgH`; spread `<2 %`; rest `<1e-2 m/s` | **PASS**, ratio `0.8208`, `p_min +8.21 Pa`, spread `0.016 %`, rest `1.42e-15 m/s` (run, exit 0) | band passes an 18 % gradient under-prediction; Bui part is sign/spread only; rest state has no external reference |
| `column_collapse` | Lube 2005 / Lajeunesse 2005 via LSP 2011 Eqs. 3.1–3.2 | **experimental** | per-aspect Lube-Lajeunesse envelopes; `a=2` `[2.40,3.60]`/`[0.80,1.70]`; arrest + bounded | **FAIL** — `a=0.5` `0.10` vs `[0.60,1.10]`; `a=1` `0.90` vs `[1.20,2.20]`; `a=6` `8.70` vs `[6.27,7.59]`; `a=2,3` PASS; negctl rejected (run, `validation/run.sh` exit 1) | genuine model miss at low and high `a`; no cross-code partner (DIRT's own is WITHHELD) |
| `footpad` | Bekker 1956/1969, Wong 2008; DIRT DEM `bench_plate_sinkage` | empirical correlation + cross-code | `n ∈[0.824,1.600]`; `R² ≥0.90`; rise `≥500 Pa`; monotone; zero-g rejected | **PASS**, `n = 0.9565`, `R² = 0.9599`, rise `1577.2 Pa`; zero-g rejected (run, exit 0) | oracle is a DIRT benchmark DIRT itself calls *diagnostic*; band ~2× wide; exponent only, no prefactor |
| Haff / Bagnold element + demo checks | Haff 1983; Bagnold 1954 | analytical/law, *self-consistent* | Haff rel. err `<1e-2` (unit) / `<0.05` (example); Bagnold ratio `4 ± 0.2` | **PASS** (run, exit 0) | coefficients come from the code's own closure; exponent-only assertions |

---

## Missing validation

Physics dev_soil_sph implements but does **not** validate against an independent
reference, ranked by how much a skeptic would weigh it. Each is emitted as a
`FOLLOWUP` line for the planner. Where a sibling repo already has a benchmark
for the same physics (found with `~/projects/repo-atlas/bin/atlas similar`), it
is named as the oracle to reuse rather than rebuild.

**1. The kinetic-theory collisional branch has no external oracle.** `p_KT`,
`η_KT`, `κ`, the production term, and the cooling term are the whole basis of
the de-fluidization physics the project exists to model, and every check on them
(four unit tests, `haff_cooling`, `shear_heating`, `conduction_test`) compares
the closure against itself. DIRT already has the matching DEM oracles:
`bench_sphere_haff_cooling` (Haff curve + LAMMPS overlay at matched `e`, `Φ`,
`d`) and `bench_lebc_shear` (Bagnold-normalized normal and shear stresses against
Lun / extended kinetic theory *and* independent LAMMPS, Fortran and LIGGGHTS
results, on the same Lees-Edwards rig `shear_heating` already uses via
`soil_deform`). This is the single highest-value gap: the oracle exists, the rig
matches, and nothing has been compared.

FOLLOWUP: sg-dev_soil_sph-bench-kt-lebc-crosscode — add `examples/bench_kt_lebc/` comparing dev_soil_sph's two-branch KT stresses under `soil_deform` Lees-Edwards shear against DIRT `bench_lebc_shear`'s frictionless kinetic-theory dataset (Lun / extended KT + LAMMPS/Fortran/LIGGGHTS), matched on `e`, `d`, `ρ_s`, `Φ`; gate Bagnold-normalized `p` and `τ` per solid fraction with the band quoted from the DIRT dataset, PASS/FAIL and `sweep.py`-regenerated plots.

FOLLOWUP: sg-dev_soil_sph-bench-haff-vs-dem — add `examples/bench_haff_crosscode/` comparing dev_soil_sph's homogeneous cooling curve against DIRT `bench_sphere_haff_cooling`'s DEM+LAMMPS cooling trajectory at matched restitution, diameter and solid fraction, gating the `1/√T` linearity slope and `τ` rather than re-deriving `A` from dev_soil_sph's own formula.

**2. Granular-temperature conduction has no independent reference.**
`conduction_test` fits the SPH Laplacian against `−κk²` using the same `κ` the
code supplies, with a 20 % band. The inhomogeneous conduction problem — the one
that actually exercises `κ` — is untested. DIRT's `bench_granular_conductivity`
(vibro-fluidized bed, oscillating base wall, steady `Φ(y)` and `T(y)` profiles,
Fourier-law `κ*(Φ)` against kinetic theory with a `[0.4, 6.0]` median band) is
the protocol; grass's `examples/heat_diffusion_1d` supplies an analytical
mode-decay oracle for the operator itself.

FOLLOWUP: sg-dev_soil_sph-bench-conduction-mode-decay — replace the self-referential slope check with `examples/bench_conduction_decay/`: impose a single Fourier mode of `T`, measure the decay rate against the analytical `exp(−κk²t)` with `κ` held fixed, sweep `k` and resolution, and gate the fitted exponent (pattern: grass `examples/heat_diffusion_1d`).

FOLLOWUP: sg-dev_soil_sph-bench-vibrofluidized-kappa — add `examples/bench_vibrofluidized_bed/` reproducing DIRT `bench_granular_conductivity`'s oscillating-base rig in SPH and gating the measured Fourier-law `κ*(Φ)` profile against the same kinetic-theory reference and band DIRT uses.

**3. No inclined-flow / Bagnold-profile validation exists.** This is the second
gate in `docs/physics-design.md` §8 and it was never built: steady flow down an
incline should reproduce `u(z) ∝ [1 − (1 − z/H)^{3/2}]`, with **no** flow below
`arctan μ_s` and no steady state above `arctan μ_2`. It is the cleanest
independent test of the μ(I) law in a real SPH flow — no fitted constants, an
analytical profile, and two hard qualitative bounds the model can genuinely
fail — and it is exactly the flow the `simple_shear_mu_i` self-consistency
problem calls for.

FOLLOWUP: sg-dev_soil_sph-bench-bagnold-incline — add `examples/bench_bagnold_incline/` (planned as gate 2 in `docs/physics-design.md` §8): steady granular flow down an incline, gating the velocity profile against the analytical Bagnold `u(z) ∝ [1−(1−z/H)^{3/2}]` from GDR MiDi 2004, plus the two flow-threshold bounds (no steady flow below `arctan μ_s`, no steady state above `arctan μ_2`).

**4. No SPH-to-SPH or SPH-to-continuum cross-code comparison.** Everything
compared so far is either an analytical form or a DEM benchmark from the same
stack. The closest available independent continuum reference is already cited
and already plotted as a *diagnostic* in `column_collapse`: LSP (2011)'s own
μ(I) Gerris continuum run, with published `λ` coefficients. Promoting it to a
declared cross-code comparison (with its own band, separate from the
experimental envelope) would be the cheapest genuine cross-code evidence in the
repo. The nearest sibling continuum tier, `dev_soil_mpm`, is **not** a
candidate today: it implements linear elasticity only
(`src/lib.rs:364 linear_elastic_stress`) and has no μ(I) material, so an
SPH-vs-MPM granular comparison would require adding the constitutive model
there first. That ordering is worth recording rather than assuming.

FOLLOWUP: sg-dev_soil_sph-crosscode-lsp-continuum — turn the LSP 2011 μ(I) Gerris continuum curve in `column_collapse` into a declared cross-code comparison with its own quoted band and PASS/FAIL, kept strictly separate from the Lube/Lajeunesse experimental envelope so it can never widen it.

FOLLOWUP: sg-dev_soil_sph-mpm-sph-crosscode-column — once `dev_soil_mpm` has a μ(I)/Dunatunga-Kamrin material (it is linear-elastic today), add a matched column-collapse case shared between `dev_soil_sph` and `dev_soil_mpm` — same material parameters, same initial coordinates, same `a` — and gate the two solvers' run-out and deposit profile against each other, so the continuum model is tested independently of its discretization.

**5. The free surface and the dilute front are the known error source and are
not characterized.** The `column_collapse` failure shape (too stiff at low `a`,
too mobile at high `a`) and the 18 % hydrostatic gradient under-prediction both
point at surface-truncated kernel support. No benchmark isolates it: there is no
kernel-consistency measurement on a disordered or truncated particle
distribution, and no corrected-gradient (CSPM/MLS) comparison.

FOLLOWUP: sg-dev_soil_sph-bench-free-surface-consistency — add `examples/bench_kernel_consistency/` measuring the SPH gradient and Laplacian error on disordered and free-surface-truncated particle distributions against analytical polynomial fields, gating first- and second-order consistency separately in the bulk and within `2h` of a free surface, so the hydrostatic gradient deficit and the column-collapse front bias have a diagnosed cause.

**6. The separation / tension-free criterion is never tested in tension.** The
density-based `ρ < ρ_c → σ = 0` switch is checked by a unit test at a single
point and implicitly by `hydrostatic_column` *not* going into tension. No
example puts the material into sustained tension, which is the regime Bui et
al. (2008) wrote about and the one where SPH granular codes actually fail.

FOLLOWUP: sg-dev_soil_sph-bench-tension-separation — add `examples/bench_tension_separation/` (e.g. a free-falling detaching column or a rapid-withdrawal plate) that drives the material into sustained tension, and gate against the Bui et al. 2008 tensile-instability signatures quantitatively (no spurious negative pressure, bounded density spread, no clustering) rather than asserting them on a case that never goes into tension.

**7. Cohesion, lunar gravity, and `Φ(I)` dilatancy are deferred, not validated.**
`docs/physics-design.md` §10 lists these as v1+ with hooks in place. They are
correctly out of scope of this ledger — but the project's target application is
lunar regolith, so "validated for dry glass beads at `g = 9.81`" is the claim
this repo can support and should keep stating.

FOLLOWUP: sg-dev_soil_sph-gravity-scaling-audit — document and gate the gravity dependence of the existing validations (run `hydrostatic_column`, `column_collapse` `a=2`, and `footpad` at lunar `g = 1.62`) and record whether the cited experimental bands are `g`-independent, so the lunar claim is either supported or explicitly withheld.

### Also absent (verification, not physics)

Tracked in [`VERIFICATION.md`](VERIFICATION.md), repeated here as FOLLOWUP lines
because a reviewer will ask for them before any new physics benchmark.

FOLLOWUP: sg-dev_soil_sph-bench-mpi-decomposition — add `examples/bench_mpi_decomposition/` on DIRT's protocol (`1x1x1`, `2x1x1`, `2x2x1` of the same seeded run, asserted against the single-rank trajectory for particle identity, count, momentum, energy, positions and velocities), because the mid-step `forward_comm_borders` halo exchange that publishes fresh `ρ`, `p`, `σ` to ghosts — the one genuinely SPH-specific parallel construct in the stack — has never been run on more than one rank.

FOLLOWUP: sg-dev_soil_sph-bench-timestep-convergence — add `examples/bench_convergence/` driving the existing SPH examples over `dt` and particle-spacing ladders (pattern: DIRT `bench_convergence`), since the repo currently has no timestep-convergence study of the solver at all and only a three-point, one-observable spatial ladder at `a = 2`.

FOLLOWUP: sg-dev_soil_sph-bench-determinism-restart — add a determinism gate (same config twice must agree byte-wise; a changed seed must differ) and a restart/checkpoint continuity gate, neither of which exists in any form.

FOLLOWUP: sg-dev_soil_sph-ci-split-validation-step — split `validation/run.sh` in CI so the known `column_collapse` experimental FAIL is reported separately from the rest of the set; today one red step hides every other regression, and the five most recent CI runs (three pushes to `main`, two pull-request runs) are all red, the latest verifiably on that step.

FOLLOWUP: sg-dev_soil_sph-ci-pin-substrate-tips — pin the `grass` and `soil` sibling checkouts in `.github/workflows/ci.yml` to the revisions in `Cargo.lock` (`grass b804e720`, `soil 107fe7a3`) instead of branch tip, so a substrate change cannot turn this repo's CI red for reasons unrelated to its own diff.

FOLLOWUP: sg-dev_soil_sph-insert-particlestore-contract — add a contract test that `sph_atom::insert_particle`'s hand-written core and `SphAtom` row pushes stay in step (it bypasses soil's `ParticleStore`, which soil's own documentation tells tiers not to do), plus a negative-config test that a malformed `[material]` or `[sph.insert]` block yields a typed error rather than a panic or a silent default.
