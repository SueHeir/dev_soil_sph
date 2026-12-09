# 2-D Re = 100 Circular Cylinder Wake Drag & Strouhal Shedding

Validates `soil_sph_physics::SphOpenBoundaryPlugin` (Tafuni et al. 2018 open
Inlet/Outlet buffers) coupled with Newtonian WCSPH (Tait EOS + Marrone δ-SPH +
Morris laminar viscosity + Adami no-slip walls) on 2-D flow past a circular
cylinder at $\text{Re} = U_\infty D / \nu = 100$.

## Primary References & Pass Bands

- Tafuni, Domínguez, Vacondio & Crespo (2018), *CMAME* **342**:604–624, §3.3
  (DualSPHysics open boundaries: $C_D \approx 1.44\text{--}1.46$,
  $\text{St} \approx 0.165\text{--}0.172$)
- Marrone et al. (2013), *J. Comput. Phys.* **245**:456–475
  ($\delta$-SPH: $C_D = 1.36$, $\text{St} = 0.168$)
- Williamson (1989), *J. Fluid Mech.* **206**:579–627
  (experiment: $\text{St} = 0.1643$)

A priori pass bands (accounting for $D/H = 10\%$ blockage ratio):
- Time-averaged drag coefficient $C_D \in [1.20, 1.65]$
- Vortex-shedding Strouhal number $\text{St} = f_s D / U_\infty \in [0.145, 0.185]$
- Sustained periodic shedding $C_{L,\text{rms}} \ge 0.05$ over $\ge 3$ cycles

## Run

```bash
python3 examples/bench_cylinder_re100/sweep.py
```
