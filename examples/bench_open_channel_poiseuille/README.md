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
