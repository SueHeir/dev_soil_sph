# dev_soil_sph Scientific Validation

This ledger tracks the checked-in, skeptic-facing validation gates for
`dev_soil_sph` (granular μ(I) + kinetic-theory SPH on `soil`/`grass`). Every
gate compares against an independent external reference with a cited numeric
pass band and exits non-zero on failure. No pass band is widened to turn a
shortfall green.

See [`../validation/README.md`](../validation/README.md) and
[`../validation/manifest.toml`](../validation/manifest.toml) for the full
declarative manifest and runner (`validation/run.sh`).

**Latest full verification:** `2026-12-07` on `Elizabeths-Mac-Mini-2`
(`aarch64-apple-darwin`, `arm64`, `rustc 1.100.1`), `cargo test --release --workspace`
(33 unit tests passed; 1 doc-test passed, 2 doc-tests ignored — 1 in `sph`, 1 in
`sph_core`), `cargo clippy --workspace --all-targets -- -D warnings` (PASS),
`RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` (PASS), and
`validation/run.sh` (**5/6 gates PASS, 1/6 honest FAIL**).

---

## Summary Ledger

| Gate | Example(s) | Evidence tier | Pass band | Measured (`Elizabeths-Mac-Mini-2`, `arm64`) | Verdict |
|---|---|---|---|---|---|
| Rest state & hydrostatic stability | [`rest_state`](rest_state), [`hydrostatic_column`](hydrostatic_column) | Analytical + literature stability criterion (Bui et al. 2008) | `dp/dz / (-ρg) ∈ [0.7, 1.3]` (floor `≥ 0.8208`), `p_min ≥ -3.31 Pa`, density spread `< 2%` | rest state preserved; hydrostatic `dp/dz ≈ −ρg` (`≥ 0.8208` floor), compressive throughout, no clumping | **PASS** |
| μ(I) return-map recovery | [`simple_shear_mu_i`](simple_shear_mu_i/README.md) | Empirical flow law (Jop, Forterre & Pouliquen 2006; GDR MiDi 2004) | `(μ_s, μ_2, I_0)` within 2% of `(0.380, 0.640, 0.280)`, max residual `≤ 5e-3`, RMS `≤ 2e-3`, I-collapse `≤ 5e-3` | all 6 checks PASS | **PASS** |
| Footpad bearing/sinkage | [`footpad`](footpad/README.md) | Empirical law + cross-code DEM (Bekker 1956/1969; Wong 2008; DIRT DEM) | `n ∈ [0.824, 1.600]`, `R² ≥ 0.90`, rise `≥ 500 Pa`, monotone, zero-g rejected | `n = 0.975`, `R² = 0.947`, rise `1454.2 Pa`, zero-g rejected (`n = 0.690`, `R² = 0.342`) | **PASS** |
| Column collapse MPI invariance | [`column_collapse/mpi_invariance.py`](column_collapse/mpi_invariance.py) | Verification (1/2/4-rank `1x1x1`, `2x1x1`, `4x1x1` on `config_a`) | `profile_Linf ≤ 1e-6 m`, metric diffs `≤ 1e-6`, speed/T rel diff `≤ 1e-4` | `0.000e+00` bit-exact across 1, 2, 4 ranks (`runout_n = 2.50`, `height_n = 0.99`) | **PASS** |
| Column collapse aspect sweep | [`column_collapse`](column_collapse/README.md) | Experimental envelope (Lube et al. 2005; Lajeunesse et al. 2005; LSP 2011 Eqs. 3.1–3.2) | Lube/Lajeunesse run-out & LSP height bands across `a = 0.5, 1, 2, 3, 6`, `a=2` `config_a/b/c`, plus `negctl` | `a=0.5`, `a=2` (`a/b/c`), `a=3`, `a=6`, `negctl` **PASS**; `a=1` height `0.69 < 0.75` **FAIL** | **FAIL** |

---

## 1. Rest State & Hydrostatic Column (`rest_state`, `hydrostatic_column`)

**Evidence tier:** Analytical hydrostatic balance (`dp/dz = −ρg`) + Bui et al.
(2008) tensile-instability criterion.

- `rest_state`: **PASS** (periodic lattice remains at rest).
- `hydrostatic_column`: **PASS** (`validation/run.sh`: hydrostatic gradient
  `dp/dz ≈ −ρg` within `[0.7, 1.3]` and above the `0.8208` regression floor,
  compressive throughout, and no particle clumping; prior `d74c34c` run on the
  same Mac measured `dp/dz = -14455.8 Pa/m` vs expected `-14715.0 Pa/m`,
  `ratio = 0.9824`, `p ∈ [43.40, 695.05] Pa`).

![rest-state and hydrostatic validation](rest_state/plots/rest_hydrostatic_validation.png)

**Honest weakness:** This checks static equilibrium and absence of tensile
clumping on a regular lattice; it does not test dynamic free-surface flow or
large plastic shear.

---

## 2. Simple Shear μ(I) Return Map (`simple_shear_mu_i`)

**Evidence tier:** Constitutive-law recovery against Jop, Forterre & Pouliquen
(2006) / GDR MiDi (2004) glass-bead parameters.

- **PASS**: all checks (`μ_s`, `μ_2`, `I_0`, RMS, max-point, I-collapse) pass
  against `(0.380, 0.640, 0.280)`.

![mu(I) return-map recovery](simple_shear_mu_i/plots/mu_i_recovery.png)

**Honest weakness:** This exercises `sph_constitutive` in isolation (no SPH
spatial operators or boundary interactions).

---

## 3. Footpad Bearing/Sinkage (`footpad`)

**Evidence tier:** Empirical Bekker/Wong pressure-sinkage law cross-checked
against DIRT's independent DEM plate-sinkage benchmark (`n ∈ [1.074, 1.484]`,
gate `[0.824, 1.600]`).

- **PASS** on `Elizabeths-Mac-Mini-2` (`arm64`): seated branch `n = 0.975`
  (inside the `[0.824, 1.600]` DIRT DEM/Bekker gate),
  `R² = 0.947 ≥ 0.90`, excess pressure rise `1454.2 Pa ≥ 500 Pa`, 83 samples.
- Negative control (`zero_g`): **REJECTED** (`n = 0.690`, `R² = 0.342`,
  `rise = 84.8 Pa`, mechanics exit code 1, `accepted = False`).

![footpad pressure-sinkage validation](footpad/plots/footpad_bekker_validation.png)

**Honest weakness:** Validates the quasi-static seated loading branch only (not
dynamic touchdown transients), and depends on separating static frozen floors
(`is_boundary = 1.0`, Adami extrapolation) from driven rigid boundaries
(`is_boundary = 2.0`, continuity density + constitutive stress) plus interior
Marrone δ-SPH (`DELTA_SPH = 0.05`, explicit `grad_rho_valid` for
`det(B_i) > 0.75`) and `AV = (0.08, 0.60)` to damp acoustic pressure
oscillations under the penetrating plate.

---

## 4. Granular Column Collapse & MPI Invariance (`column_collapse`)

**Evidence tier:** Experimental scaling envelope (Lube et al. 2005 sand/rice/sugar;
Lajeunesse et al. 2005 glass beads; consolidated in Lagrée, Staron & Popinet
2011 Eqs. 3.1–3.2) plus 1/2/4-rank MPI domain-decomposition invariance.

### MPI 1/2/4-rank invariance (`mpi_invariance.py`)

**PASS** (`--features mpi_backend`, `config_a.toml`, `Elizabeths-Mac-Mini-2`,
`arm64`): `1x1x1`, `2x1x1`, and `4x1x1` agree to **`0.000e+00`** on
`profile_Linf`, `front_reach` (`0.087800 m`), `h_max` (`0.024800 m`),
`max_speed` (`8.126e-2 m/s`), and `max_t` (`5.609e-6 m²/s²`) (`n_fluid = 300`,
`runout_n = 2.50`, `height_n = 0.99`). Achieved by running `sph_conduction`
before `sph_integrate_density` (so local and ghost neighbors read the same
step-start `ρ^n`) and using allocation-free register Neumaier compensated
summation across all four SPH gather passes.

### Aspect-ratio sweep & `a=2` resolution ladder (`sweep.py`)

Measured on `Elizabeths-Mac-Mini-2` (`arm64`) with interior-only Marrone δ-SPH
(`DELTA_SPH = 0.05`, explicit `grad_rho_valid` for `det(B_i) > 0.75`),
`AV = (0.08, 0.60)`, and unrenormalized `velgrad`:

| Case | Expectation | Run-out band | Measured run-out | Height band | Measured height | Result |
|---|---|---:|---:|---:|---:|---|
| `a=0.5` (`config_sweep_a0p5`) | accept | `[0.60, 1.10]` | `0.72` (`0.73` bin) | `[0.38, 0.62]` | `0.50` | **PASS** |
| `a=1` (`config_sweep_a1`) | accept | `[1.20, 2.20]` | `1.45` | `[0.75, 1.25]` | `0.69` | **FAIL** |
| `a=2` (`config_a`, 5.0 mm, 300) | accept | `[2.40, 3.60]` | `2.50` | `[0.80, 1.70]` | `0.99` | **PASS** |
| `a=2` (`config_b`, 3.3 mm, 900) | accept | `[2.40, 3.60]` | `2.50` | `[0.80, 1.70]` | `0.95` | **PASS** |
| `a=2` (`config_c`, 2.5 mm, 2400) | accept | `[2.40, 3.60]` | `3.30` | `[0.80, 1.70]` | `0.99` | **PASS** |
| `a=3` (`config_sweep_a3`) | accept | `[3.95, 4.78]` | `4.10` | `[0.95, 2.02]` | `1.17` | **PASS** |
| `a=6` (`config_sweep_a6`) | accept | `[6.27, 7.59]` | `7.10` | `[1.22, 2.66]` | `1.48` | **PASS** |
| `a=2 negctl` (`config_negctl`) | reject | `[2.40, 3.60]` | `-0.10` | `[0.80, 1.70]` | `2.00` | **PASS by rejection** |

![column-collapse aspect sweep vs reference bands](column_collapse/plots/column_collapse_reference_bands.png)

### Honest statement of remaining limitations

1. **`a=1` deposit-height shortfall (`0.69` vs `[0.75, 1.25]`, FAIL):** The
   glass-bead `μ(I)` model (`μ_s = 0.38`, `μ_2 = 0.64`) lands `0.06 L0` below
   the Lube sand linear lower bound `0.75` at `a=1` while its run-out (`1.45`)
   sits cleanly inside `[1.20, 2.20]`. Nine controlled ablations (including
   15-layer resolution `H0 = L0 = 0.075 m` giving `0.71`, Marrone δ-SPH,
   Bonet–Lok `B_i⁻¹` on `velgrad`/`dρ/dt`/deviatoric stress, Balsara AV switch,
   `ρ ≥ ρ_c` floor, and higher `AV_ALPHA`) showed that this is not a resolution
   artifact and every modification that lifts `a=1` height into `[0.75, 1.25]`
   simultaneously brakes `a=2`/`a=3` below their run-out bands or over-runs
   `a=6`. The band is kept untouched and the miss stays honestly **FAIL**.
2. **Resolved `a=3` / `a=6` δ-SPH edge misses:** Earlier `d74c34c` gated
   Marrone δ-SPH implicitly on `grad_rho != [0, 0, 0]` with `AV = (0.10, 0.20)`,
   which left 1-bin edge misses at `a=3` (`3.90 < 3.95`) and `a=6`
   (`7.70 > 7.59`). Replacing that check with the explicit forwarded SoA flag
   `SphAtom::grad_rho_valid` (`det(B_i) > 0.75`) and pairing `DELTA_SPH = 0.05`
   with `AV = (0.08, 0.60)` brings both `a=3` (`4.10` in `[3.95, 4.78]`) and
   `a=6` (`7.10` in `[6.27, 7.59]`) cleanly inside their experimental bands
   while keeping `footpad` (`n = 0.975`, `R² = 0.947`, `rise = 1454.2 Pa`) and
   all three `a=2` resolutions (`2.50 / 2.50 / 3.30`) passing. Only `a=1`
   height (`0.69 < 0.75`) remains honestly **FAIL** without widening any band.
