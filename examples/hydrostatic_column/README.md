# `hydrostatic_column` — hydrostatic pressure and tensile-stability check

A granular-SPH column settles under gravity onto frozen boundary layers. At rest,
the pressure should rise linearly with depth, with `dp/dz = -rho*g`, and the
column should stay compressive and smooth rather than developing the tensile
instability described by Bui et al. (2008).

## Reference

- Bui, Fukagawa, Sako & Ohno (2008), *IJNAMG* **32**:1537,
  DOI [10.1002/nag.688](https://doi.org/10.1002/nag.688), for the tensile
  instability failure mode: spurious tension and particle clustering.
- Hydrostatic equilibrium gives the pressure-gradient reference
  `dp/dz = -rho*g` with `rho = 1500 kg/m^3` and `g = 9.81 m/s^2`.

## Run and plot

```sh
source ~/projects/.build-env
$BENCH_PYTHON examples/hydrostatic_column/sweep.py
```

The script runs the example, parses its own PASS output, and regenerates the
checked-in figure below.

![hydrostatic column validation](plots/hydrostatic_column_validation.svg)

Pressure slab means are compared with the hydrostatic reference, the accepted
`0.7-1.3 x -rho*g` gradient band, and the regression floor; the same run also
shows the tensile-instability pressure and density-spread gates passing.

Latest measured result (2026-12-26, `x86_64` Linux): `dp/dz = -14651.2 Pa/m` vs
`-rho*g = -14715.0 Pa/m` (`dp/dz / (-rho*g) = 0.9957`, was `0.9896` before granular walls
carried their own stress; regression floor `>= 0.9800`), `p_min = 43.81 Pa`
(`p in [43.81, 704.65] Pa`) against the `-3.31 Pa` limit, density spread `0.018%` against the
`2%` limit, max fluid speed `3.440e-3 m/s`. Exit 0 = PASS, nonzero = FAIL.

The gradient result is weak evidence: it is one sample of a column that still bounces. The same
run gives `0.77` at step 3900 and `0.48` at step 4100. A column started out of balance also
rings longer with the present walls (`0.45 mm/s` rms at 0.6 s, `0.004 mm/s` before). See
[`../VALIDATION.md`](../VALIDATION.md), section 1.
