# dev_soil_sph

> **Development-stage research tier.** `dev_soil_sph` is a proof-of-concept
> granular-SPH physics tier built on the `grass` scheduler and `soil` particle
> substrate. Treat it as research code: read the validation ledgers, run the
> verification and validation gates, and do not assume production readiness just
> because an example runs.

`dev_soil_sph` implements a meshfree granular-continuum model for dry
glass-bead-like materials: Wendland C2 SPH density/gradient operators, a
density-based tension-free separation criterion, a Dunatunga–Kamrin-style
elasto-viscoplastic stress update with a Jop / GDR MiDi μ(I) Drucker–Prager flow
law, and a Lun / Gidaspow kinetic-theory collisional branch with granular
temperature `T`. It is a sibling physics tier to DIRT and `dev_soil_peri`, not a
DEM solver.

## Architecture on the GRASS → SOIL stack

```text
GRASS   framework: App / Plugin / Scheduler / IO / MPI / coupling    (no particles)
  └─ SOIL   substrate: Atom, AtomData, domain decomp, halo comm, neighbor lists
       ├─ DIRT            DEM physics (pairwise contact)
       ├─ dev_soil_peri   peridynamics (bond forces, fracture)
       └─ dev_soil_sph    granular-continuum SPH (kernels + μ(I) + KT)
```

Neighbor search, domain decomposition, halo exchange, migration, Velocity-Verlet
integration, I/O, and MPI all live in SOIL and GRASS. This workspace contains
five thin physics crates under `crates/`:

| Crate | Role |
|---|---|
| `soil_sph_atom` | `SphAtom` per-particle SoA `AtomData` column (`#[forward]`/`#[zero]` comm contracts), `SphMaterialTable`, lattice insertion |
| `soil_sph_kernel` | Pure 2D/3D Wendland C2 smoothing kernel `W(r, h)` and analytic gradient `∇W` |
| `soil_sph_constitutive` | Pure, substrate-free Dunatunga–Kamrin μ(I) return map, granular EOS, and kinetic-theory collisional closure |
| `soil_sph_physics` | Two-pass full-list gather SPH pipeline (`PreForce` density/velgrad/conduction/constitutive + mid-step `forward_comm_borders` → `Force` momentum) |
| `soil_sph_core` | Umbrella re-exports, `CorePlugins`, `SphDefaultPlugins`, and `prelude` |

**Two-pass gather pipeline.** Unlike DEM's single pairwise contact pass, SPH
requires two neighbor passes per timestep with an explicit intra-step halo
exchange (`soil_core::forward_comm_borders`) in between so ghost neighbors carry
freshly updated `(ρ, p, σ, T, grad_rho_valid)` before the momentum pass. All
passes use the full neighbor list (`[neighbor] newton = false`) with
allocation-free register Neumaier compensated summation, avoiding reverse-comm
timing conflicts and MPI neighbor-order drift.

**Physics & discretization summary.**
- **Lagrangian continuity & momentum:** `Dρ/Dt = −ρ ∇·v` (difference form,
  avoiding free-surface kernel-deficiency underestimates) and
  `Dv/Dt = (1/ρ) ∇·σ + g` (symmetric conservative form `m_j(σ_i/ρ_i² + σ_j/ρ_j²)·∇W_ij`).
- **Kernel & stability:** 3D Wendland C2 (support `2h`, non-negative Fourier
  transform to suppress pairing/tensile instability), explicit symplectic
  Velocity Verlet (`float64` mandatory), interior-only Marrone δ-SPH density
  diffusion (`DELTA_SPH = 0.05` where `det(B_i) > 0.75`), Monaghan artificial
  viscosity (`AV = (0.08, 0.60)`), and Adami et al. (2012) hydrostatic
  pressure extrapolation on static frozen walls (`is_boundary == 1.0`) and driven rigid
  boundaries (`is_boundary == 2.0`). Granular walls follow the μ(I) law for their shear
  traction; `wall_friction` on a frozen block sets a smoother wall.
- **Two-branch constitutive law (`σ = σ_contact(Φ) + σ_KT(T, Φ)`):** below
  critical density `ρ_c = Φ_c ρ_s`, the enduring-contact branch disconnects
  (`p = 0, s = 0`; tension-free separation); above `ρ_c`, a weakly-compressible
  linear granular EOS `p(ρ) = K(ρ/ρ_c − 1)` (`c_s ≥ 10 v_max`) pairs with a
  Jaumann hypoelastic predictor and cancellation-safe μ(I) Drucker–Prager return
  map. When granular temperature `T > 0`, the Lun/Gidaspow kinetic-theory branch
  adds collisional pressure and shear viscosity with balance
  `DT/Dt = P − Γ + (2/3ρ) ∇·(κ∇T)`.
- Full equations, literature citations, and calibration constants live in the
  crate rustdocs (`cargo doc --workspace --no-deps`) and
  [`examples/VALIDATION.md`](examples/VALIDATION.md).

## From an SPH App to a coupled participant

SOIL defines and stores the particle data model; SPH plugins in this repo own
the continuum operators and constitutive state. GRASS holds those resources in
the App and schedules the systems, but does not define particles or SPH fields.
A cross-substrate coupling therefore lives outside both solvers. The runnable
consumer is
[`dev_couple_sph_cfd`](https://github.com/SueHeir/dev_couple_sph_cfd): its
[`seam.rs`](https://github.com/SueHeir/dev_couple_sph_cfd/blob/main/crates/sph_cfd/src/seam.rs)
reads and writes solver resources from the parent between child ticks. It does
not place cross-App access inside the SPH child scheduler.

## Start here

| Document / Resource | Purpose |
|---|---|
| [`DISCLAIMER.md`](DISCLAIMER.md) | Provenance and dev-tier caution. |
| [`examples/VALIDATION.md`](examples/VALIDATION.md) | Skeptic-facing scientific validation ledger, cited pass bands, honest caveats, calibration anchors, and demos. |
| [`examples/VERIFICATION.md`](examples/VERIFICATION.md) | Numerical and parallel verification (`rest_state`, `column_collapse` MPI 1/2/4-rank invariance, constitutive RK4 tests). |
| [`examples/ci_validation.py`](examples/ci_validation.py) | Unified CI/local validation runner (`--suite smoke\|full\|all`, `--list`). |
| `cargo doc --workspace --no-deps` | Crate-level architecture, SPH primer, constitutive equations, and API docs. |

## Validation & Verification Status

The current validated set is deliberately small and numeric. Each gate exits
non-zero when it leaves the documented pass band.

| Gate | Example(s) | Independent reference / check | Current status |
|---|---|---|---|
| μ(I) return-map recovery | [`examples/simple_shear_mu_i`](examples/simple_shear_mu_i/README.md) | Jop, Forterre & Pouliquen 2006; GDR MiDi 2004 | **PASS**: fitted `mu_s = 0.38001`, `mu_2 = 0.63985`, `I_0 = 0.28042` against glass-bead constants. |
| Hydrostatic stability | [`examples/hydrostatic_column`](examples/hydrostatic_column/README.md) | Bui, Fukagawa, Sako & Ohno 2008 tensile-instability criterion | **PASS**: hydrostatic gradient ratio `0.9896` within `[0.7, 1.3] × (−ρg)` (above `0.9800` floor), strictly compressive (`p_min = +43.98 Pa`), density spread `0.018%`. |
| Footpad bearing/sinkage | [`examples/footpad`](examples/footpad/README.md) | Bekker/Wong pressure-sinkage; independent DIRT DEM plate-sinkage benchmark | **FAIL**: seated branch `n = 0.744 < 0.824` (`R² = 0.943`, rise `1056.7 Pa`); zero-gravity control is rejected. The earlier PASS (`0.970`) depended on the seating depth, start and plate speed (2026-12-26). |
| Column collapse aspect sweep | [`examples/column_collapse`](examples/column_collapse/README.md) | Lube/Lajeunesse 2005 via Lagrée, Staron & Popinet 2011 | **FAIL**: `a = 0.5` (`0.63`), `a = 2` `config_c` (`3.30`), `a = 3` (`4.10`), `a = 6` (`7.50`), and wrong-physics negative control PASS; `a = 1` run-out (`1.15 < 1.20`) and height (`0.72 < 0.75`), and `a = 2` run-out at `config_a` (`2.30 < 2.40`) and `config_b` (`2.10 < 2.40`) FAIL (2026-12-26). |
| Rest-state & MPI verification | [`examples/rest_state`](examples/rest_state/README.md), [`examples/column_collapse/mpi_invariance.py`](examples/column_collapse/mpi_invariance.py) | Numerical equilibrium & 1/2/4-rank MPI invariance (`examples/VERIFICATION.md`) | Rest state **PASS** (`4.735e-15 m/s`). Rank gate **FAIL**: profiles on `1x1x1`, `2x1x1`, `4x1x1` agree to `0.000e+00 m`, but `config_a` misses its run-out band and the maximum speed differs by up to `3.4e-3` (relative) from round-off growth (2026-12-26). |

Run the checked-in validation harness:

```bash
python3 examples/ci_validation.py --suite smoke   # green no-MPI gates
python3 examples/ci_validation.py --suite full    # all green gates incl. MPI invariance
python3 examples/ci_validation.py --suite all     # includes honest-FAIL column_collapse sweep
```

The μ(I) isolation gate can also be run directly:

```bash
cargo run --release --example simple_shear_mu_i
```

## Demoted Demos

These examples remain useful smoke tests or coupling seeds, but they are **not**
part of the validation claim because they do not recover an independent
experimental or cross-code reference (see the Demos section in
[`examples/VALIDATION.md`](examples/VALIDATION.md)):

| Demo | Role |
|---|---|
| [`examples/haff_cooling`](examples/haff_cooling) | Kinetic-theory granular-temperature decay smoke check. |
| [`examples/shear_heating`](examples/shear_heating) | Shear-production / Bagnold steady-state operator showcase. |
| [`examples/conduction_test`](examples/conduction_test) | SPH Laplacian conduction operator check. |
| [`examples/defluidization`](examples/defluidization) | KT-to-contact stress hand-off transient; SPH–CFD seed. |

The distinction matters: demos can prove that machinery executes, while
validations prove that `dev_soil_sph` reproduces a published physical target
within a declared numerical band.
