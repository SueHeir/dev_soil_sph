# Open-Channel Poiseuille Flow (Tafuni et al. 2018 Open Inlet/Outlet Buffers)

Validates the Tafuni et al. (2018) open-boundary buffer implementation
(`soil_sph_physics::SphOpenBoundaryPlugin`) on pressure-driven laminar plane
Poiseuille flow with **zero body force** ($g = 0$):

- **Inlet buffer** ($x \in [-4\Delta, 0]$): prescribed parabolic Poiseuille velocity
  $u_x(z) = 4 U_{\max} (z/H)(1 - z/H)$ + 1st-order MLS ghost-node extrapolated
  pressure; dynamically promotes crossed particles to free fluid and spawns
  replacements at $x - 4\Delta$.
- **Outlet buffer** ($x \in [L, L + 4\Delta]$): 1st-order MLS ghost-node
  extrapolated velocity + prescribed constant pressure $p_{\text{out}} = 50\text{ Pa}$;
  demotes exiting fluid particles and removes them past $x = L + 4\Delta$.
- **Exact analytical solution:**
  $$u_x(z) = 4 U_{\max}\frac{z}{H}\left(1 - \frac{z}{H}\right), \qquad
    \frac{\partial p}{\partial x} = -\frac{8\mu U_{\max}}{H^2} = -120\text{ Pa/m}.$$

## Run

```bash
python3 examples/bench_open_channel_poiseuille/sweep.py
python3 examples/bench_open_channel_poiseuille/mpi_invariance.py
```

## Results (2026-12-09, `Elizabeths-Mac-Mini-2`, `aarch64-apple-darwin`, `rustc 1.100.1`)

Pass band (a priori, in `main.rs`): velocity rel. L2 `< 5 %`, `|dp/dx − exact|/|exact| < 10 %`,
max transverse velocity `< 5 % U_max`, and at least 30 particles spawned and 30 removed.

| Case | L2(u_x) | dp/dx [Pa/m] (exact −120) | rel. err | spawned / removed | Verdict |
|---|---|---|---|---|---|
| `config.toml` (`H/Δ = 10`) | `1.82 %` | `−118.44` | `1.30 %` | 64 / 56 | **PASS** |
| `config_fine.toml` (`H/Δ = 16`) | `1.93 %` | `−122.20` | `1.83 %` | 156 / 144 | **PASS** |
| `config_negctl.toml` (μ × 3) | `2.69 %` | `−350.07` | `192 %` | 40 / 28 | rejected → **PASS** |
| MPI 1 / 2 / 4 ranks (`x` split) | bit-exact (`0.000e+00` diffs in L2, dp/dx, KE, counts) | | | 64 / 56 each | **PASS** |

Raw numbers: `plots/open_channel_poiseuille_results.csv`,
`plots/open_channel_poiseuille_mpi_invariance.csv`.

**Weaknesses.** The error does not fall with resolution (1.82 % to 1.93 %). It is
an O(2 %) floor from weak compressibility (ρ varies by about 2 %) and the
wall and buffer treatment, so this gate shows the buffers produce the
correct pressure drop and profile but does not measure a convergence order.
The case is Re = 1 and short (`L = 4H`). The sweep needs matplotlib; on the
Macs run it as `uv run --with matplotlib python3 .../sweep.py`.
