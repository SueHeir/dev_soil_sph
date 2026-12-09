#!/usr/bin/env python3
"""1/2/4-rank MPI invariance gate for Newtonian WCSPH (Tait EOS + Marrone
delta-SPH + Morris viscosity) across hydrostatic, Couette, Poiseuille, and
2-D dam-break verification cases.

Builds `wcsph_verify` with `--features mpi_backend`, runs 1-, 2-, and 4-rank
x-decompositions (`1x1x1`, `2x1x1`, `4x1x1`) of all four cases, and asserts
that both the analytical/physical pass bands and tight MPI rank invariance hold.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]

RANK_LAYOUTS = [
    (1, 1, 1, 1),
    (2, 2, 1, 1),
    (4, 4, 1, 1),
]

CASES: dict[str, str] = {
    "hydrostatic": """
[comm]
processors_x = {px}
processors_y = {py}
processors_z = {pz}

[domain]
x_low = 0.0
x_high = 0.16
y_low = 0.0
y_high = 0.04
z_low = -0.04
z_high = 0.14
boundary_x = "periodic"
boundary_y = "periodic"
boundary_z = "fixed"

[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.032

[gravity]
gx = 0.0
gy = 0.0
gz = -9.81

[verify]
case = "hydrostatic"
h0 = 0.10
rho0 = 1000.0
g = 9.81

[sph]
[[sph.fluids]]
name = "water"
rho_0 = 1000.0
c_0 = 20.0
gamma = 7.0
mu = 1.002e-3
delta_sph = 0.1

[[sph.insert]]
material = "water"
region_min = [0.0, 0.0, -0.03]
region_max = [0.16, 0.04, 0.0]
spacing = 0.01
frozen = true

[[sph.insert]]
material = "water"
region_min = [0.0, 0.0, 0.0]
region_max = [0.16, 0.04, 0.10]
spacing = 0.01
hydrostatic_init = true

[[run]]
name = "hydrostatic"
steps = 400
dt = 1.5e-4
""",
    "couette": """
[comm]
processors_x = {px}
processors_y = {py}
processors_z = {pz}

[domain]
x_low = 0.0
x_high = 0.016
y_low = 0.0
y_high = 0.004
z_low = -0.0035
z_high = 0.0135
boundary_x = "periodic"
boundary_y = "periodic"
boundary_z = "fixed"

[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.0032

[gravity]
gx = 0.0
gy = 0.0
gz = 0.0

[verify]
case = "couette"
h0 = 0.01
u_ref = 0.01

[sph]
[[sph.fluids]]
name = "viscous"
rho_0 = 1000.0
c_0 = 0.1
gamma = 7.0
mu = 0.1
delta_sph = 0.1
p_background = 0.0
clamp_negative_pressure = false
no_slip_walls = true

[[sph.insert]]
material = "viscous"
region_min = [0.0, 0.0, -0.00301]
region_max = [0.016, 0.004, 0.0]
spacing = 0.001
frozen = true

[[sph.insert]]
material = "viscous"
region_min = [0.0, 0.0, 0.0]
region_max = [0.016, 0.004, 0.01]
spacing = 0.001

[[sph.insert]]
material = "viscous"
region_min = [0.0, 0.0, 0.01]
region_max = [0.016, 0.004, 0.01301]
spacing = 0.001
frozen = true
boundary_velocity = [0.01, 0.0, 0.0]

[[run]]
name = "couette"
steps = 1600
dt = 3.0e-4
""",
    "poiseuille": """
[comm]
processors_x = {px}
processors_y = {py}
processors_z = {pz}

[domain]
x_low = 0.0
x_high = 0.016
y_low = 0.0
y_high = 0.004
z_low = -0.0035
z_high = 0.0135
boundary_x = "periodic"
boundary_y = "periodic"
boundary_z = "fixed"

[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.0032

[gravity]
gx = 0.08
gy = 0.0
gz = 0.0

[verify]
case = "poiseuille"
h0 = 0.01
nu = 1.0e-4
fx = 0.08

[sph]
[[sph.fluids]]
name = "viscous"
rho_0 = 1000.0
c_0 = 0.1
gamma = 7.0
mu = 0.1
delta_sph = 0.1
p_background = 0.0
clamp_negative_pressure = false
no_slip_walls = true

[[sph.insert]]
material = "viscous"
region_min = [0.0, 0.0, -0.00301]
region_max = [0.016, 0.004, 0.0]
spacing = 0.001
frozen = true

[[sph.insert]]
material = "viscous"
region_min = [0.0, 0.0, 0.0]
region_max = [0.016, 0.004, 0.01]
spacing = 0.001

[[sph.insert]]
material = "viscous"
region_min = [0.0, 0.0, 0.01]
region_max = [0.016, 0.004, 0.01301]
spacing = 0.001
frozen = true

[[run]]
name = "poiseuille"
steps = 1800
dt = 3.0e-4
""",
    "dambreak": """
[comm]
processors_x = {px}
processors_y = {py}
processors_z = {pz}

[domain]
x_low = -0.04
x_high = 0.44
y_low = 0.0
y_high = 0.04
z_low = -0.04
z_high = 0.22
boundary_x = "fixed"
boundary_y = "periodic"
boundary_z = "fixed"

[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.032

[gravity]
gx = 0.0
gy = 0.0
gz = -9.81

[verify]
case = "dambreak"
l0 = 0.10
h0 = 0.10

[sph]
[[sph.fluids]]
name = "water"
rho_0 = 1000.0
c_0 = 20.0
gamma = 7.0
mu = 1.002e-3
delta_sph = 0.1

[[sph.insert]]
material = "water"
region_min = [-0.03, 0.0, -0.03]
region_max = [0.43, 0.04, 0.0]
spacing = 0.01
frozen = true

[[sph.insert]]
material = "water"
region_min = [-0.03, 0.0, 0.0]
region_max = [0.0, 0.04, 0.18]
spacing = 0.01
frozen = true

[[sph.insert]]
material = "water"
region_min = [0.40, 0.0, 0.0]
region_max = [0.43, 0.04, 0.18]
spacing = 0.01
frozen = true

[[sph.insert]]
material = "water"
region_min = [0.0, 0.0, 0.0]
region_max = [0.10, 0.04, 0.10]
spacing = 0.01
hydrostatic_init = true

[[run]]
name = "dambreak"
steps = 800
dt = 1.5e-4
""",
}

FLOAT_METRICS_COMMON = [
    "total_mass",
    "rel_l2",
    "v_max",
    "max_speed",
    "z_max",
    "rho_min",
    "rho_max",
    "sum_p",
    "sum_ke",
]
# `x_front` is a physical surge-front observable on fixed-x domains (dambreak);
# on periodic-x domains, raw unwrapped coordinates depend on neighbor-rebuild
# wrap cadence across rank boundaries.
FIXED_X_CASES = {"dambreak"}

REL_TOL = 1.0e-7
ABS_TOL = 1.0e-10


def parse_metrics(stdout: str) -> dict[str, float]:
    out: dict[str, float] = {}
    for line in stdout.splitlines():
        m = re.match(r"^METRIC\s+(\w+)=(.+)$", line.strip())
        if not m:
            continue
        k, v = m.group(1), m.group(2)
        if k == "case":
            continue
        out[k] = float(v)
    return out


def main() -> int:
    mpirun = shutil.which("mpirun") or shutil.which("mpiexec")
    if not mpirun:
        print("FAIL: mpirun/mpiexec not found on PATH")
        return 1

    print("=== building wcsph_verify with --features mpi_backend ===", flush=True)
    subprocess.run(
        [
            "cargo",
            "build",
            "--release",
            "--features",
            "mpi_backend",
            "--example",
            "wcsph_verify",
        ],
        cwd=ROOT,
        check=True,
    )
    binary = ROOT / "target" / "release" / "examples" / "wcsph_verify"

    scratch_parent = Path(os.environ.get("TMPDIR", str(HERE)))
    scratch_parent.mkdir(parents=True, exist_ok=True)
    all_ok = True

    with tempfile.TemporaryDirectory(prefix="wcsph_mpi_", dir=scratch_parent) as tmp:
        tmp_path = Path(tmp)
        for case_name, tmpl in CASES.items():
            print(f"\n=== Case: {case_name} ===", flush=True)
            ref: dict[str, float] | None = None
            for np_ranks, px, py, pz in RANK_LAYOUTS:
                cfg_path = tmp_path / f"{case_name}_np{np_ranks}.toml"
                cfg_path.write_text(tmpl.format(px=px, py=py, pz=pz), encoding="utf-8")
                cmd = [mpirun, "-np", str(np_ranks), str(binary), str(cfg_path)]
                proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
                if proc.returncode != 0:
                    print(proc.stdout)
                    print(proc.stderr, file=sys.stderr)
                    print(f"FAIL: {case_name} np={np_ranks} exited {proc.returncode}")
                    return 1
                metrics = parse_metrics(proc.stdout)
                if ref is None:
                    ref = metrics
                    print(
                        f"  np=1 ({px}x{py}x{pz}): n_fluid={int(metrics['n_fluid'])} "
                        f"rel_l2={metrics['rel_l2']:.4e} x_front={metrics['x_front']:.6f} "
                        f"sum_ke={metrics['sum_ke']:.6e} -> REF",
                        flush=True,
                    )
                else:
                    max_rel = 0.0
                    bad = []
                    if int(metrics["n_fluid"]) != int(ref["n_fluid"]):
                        bad.append(
                            f"n_fluid({int(metrics['n_fluid'])}!={int(ref['n_fluid'])})"
                        )
                    keys = list(FLOAT_METRICS_COMMON)
                    if case_name in FIXED_X_CASES:
                        keys.append("x_front")
                    for key in keys:
                        diff = abs(metrics[key] - ref[key])
                        scale = max(abs(ref[key]), 1.0e-12)
                        rel = diff / scale
                        if diff > ABS_TOL and rel > REL_TOL:
                            bad.append(f"{key}(diff={diff:.3e},rel={rel:.3e})")
                        if diff > ABS_TOL:
                            max_rel = max(max_rel, rel)
                    status = "PASS" if not bad else f"FAIL({', '.join(bad)})"
                    if bad:
                        all_ok = False
                    print(
                        f"  np={np_ranks} ({px}x{py}x{pz}) vs np=1: "
                        f"max_rel_diff={max_rel:.3e} -> {status}",
                        flush=True,
                    )

    if all_ok:
        print("\nPASS: all 4 Newtonian WCSPH cases are invariant across 1, 2, and 4 MPI ranks")
        return 0
    print("\nFAIL: MPI invariance exceeded tolerance")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
