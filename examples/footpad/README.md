# Footpad Bearing/Sinkage

This example drives a frozen SPH plate into a granular bed and records the
vertical reaction force versus sinkage. The Rust binary still has a local
machinery check: the plate must penetrate, the bed must push upward, the force
must stay bounded, and the late reaction must exceed the early reaction.

The external validation is in `sweep.py`. It fits the seated loading branch to
the Bekker/Wong pressure-sinkage form

```text
p = (k_c / b + k_phi) z^n
```

and compares the exponent against the independent DIRT DEM plate-sinkage
benchmark in `data/dirt_bekker_reference.csv`. The gate uses the granular-soil
Bekker exponent window from the DIRT benchmark (`0.4 <= n <= 1.6`) and a tighter
band around the DIRT DEM cases with an absolute `0.25` margin. It also requires
`R^2 >= 0.90`, a rising excess pressure, and a nearly monotone seated branch.

The first 2 mm are excluded from the fit because this SPH footpad is a three
layer frozen-particle plate; those early samples are contact seating and force
offset pickup, not the Bekker loading branch. That self-consistency machinery
check remains visible in the binary output, but it is not the external oracle.

Run:

```bash
source ~/projects/.build-env
$BENCH_PYTHON examples/footpad/sweep.py
```

![footpad pressure-sinkage validation](plots/footpad_bekker_validation.png)

The plot shows the actual seated SPH pressure-sinkage branch against the
Bekker/DIRT DEM exponent gate. The zero-gravity control uses the same geometry
and material but disables gravity; it must be rejected by the same oracle.

Measured 2026-12-26: `n = 0.744`, `R² = 0.943`, rise `1056.7 Pa`: **FAIL** (`n < 0.824`).
Zero-gravity control: `n = 0.694`, `R² = 0.307`, rise `50.2 Pa` (rejected). The 2026-12-25
record was `n = 0.970`, `R² = 0.960`, rise `1016.0 Pa` (PASS).

The value changed because the plate now carries its own μ(I) shear traction. The earlier PASS
was not good evidence: the fitted `n` depends on a single pressure sample at the seating
depth, a hydrostatic start or half the plate speed reverses the verdict of both wall laws,
and the DEM reference fits absolute pressure to 30 mm at 5 g instead of the increment from 2
to 8.5 mm at 1 g. Numbers are in [`../VALIDATION.md`](../VALIDATION.md), section 3.

## References

- M. G. Bekker, *Theory of Land Locomotion*, University of Michigan Press, 1956.
- M. G. Bekker, *Introduction to Terrain-Vehicle Systems*, University of Michigan
  Press, 1969.
- J. Y. Wong, *Theory of Ground Vehicles*, 4th ed., Wiley, 2008, Ch. 2.
- DIRT `examples/bench_plate_sinkage`: independent DEM plate-sinkage benchmark
  for the same Bekker pressure-sinkage form.
