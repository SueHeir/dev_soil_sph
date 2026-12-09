#!/usr/bin/env python3
"""Analytical contact + 1/2/4-rank MPI invariance gate for STL / SDF solid walls
(`soil_sph_sdf_wall`, `field_geom::MeshSdf`) in the full SPH app.

1. Builds `sdf_wall_verify` with `--features mpi_backend` and writes the
   verification geometry as binary STL (`--write-stl`).
2. Runs four cases at 1, 2 and 4 ranks (`1x1x1`, `2x1x1`, `4x1x1`):
   - plane_bounce      elastic spring contact on an STL floor vs closed form
   - sphere_stl        elastic bounce off an STL icosphere (5120 facets)
   - sphere_analytic   the same off the analytic sphere
   - fluid_rest        WCSPH water column resting on an STL floor
   Each case must meet its own analytic band (asserted by the binary) and its
   metrics must match the 1-rank run to REL_TOL.
3. STL-vs-analytic sphere parity: the momentum difference of the scattered
   particles, normalised by the incident momentum M v0, must not exceed
   2 * eps_n, where eps_n = 4.500e-2 rad is the maximum facet-normal error of
   the subdivision-4 icosphere measured by the unit test
   `stl_icosphere_sdf_converges_to_analytic_sphere_within_sagitta_bound`
   (a normal error eps rotates a reflected velocity by at most 2 eps).

Writes `plots/sdf_wall_mpi_invariance.csv`.
"""

from __future__ import annotations

import csv
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]

RANK_LAYOUTS = [(1, 1, 1, 1), (2, 2, 1, 1), (4, 4, 1, 1)]
REL_TOL = 1.0e-9
ABS_TOL = 1.0e-14
EPS_N_SUB4 = 4.500e-2

COMM = """
[comm]
processors_x = {px}
processors_y = {py}
processors_z = {pz}
"""

FLUID = """
[sph]
[[sph.fluids]]
name = "water"
rho_0 = 1000.0
c_0 = 20.0
gamma = 7.0
mu = 1.002e-3
delta_sph = 0.1
"""

# Isolated particles: spacing 0.01, h = 0.3 * 0.01 so the kernel support
# 2h = 0.006 < spacing and no SPH pair forces act; only the wall does.
BALLISTIC = """
[domain]
x_low = 0.0
x_high = 0.16
y_low = 0.0
y_high = 0.16
z_low = -0.06
z_high = 0.12
boundary_x = "periodic"
boundary_y = "periodic"
boundary_z = "fixed"

[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.02

[gravity]
gx = 0.0
gy = 0.0
gz = 0.0
""" + FLUID + """
[[sph.insert]]
material = "water"
region_min = [{xmin}, {xmin}, 0.06]
region_max = [{xmax}, {xmax}, 0.07]
spacing = 0.01
h_factor = 0.3
velocity = [0.0, 0.0, -0.5]

[[run]]
name = "bounce"
steps = 7000
dt = 1.0e-5
"""

CASES: dict[str, str] = {
    # dt = 1e-6 (omega*dt = 1e-3): the exit-velocity band 1e-6 is a
    # time-discretisation band; at dt = 1e-5 the measured error is 6.65e-6.
    "plane_bounce": COMM + BALLISTIC.replace("{xmin}", "0.0").replace("{xmax}", "0.16")
    .replace("steps = 7000\ndt = 1.0e-5", "steps = 70000\ndt = 1.0e-6") + """
[verify]
case = "plane_bounce"
v0 = 0.5

[sdf_wall]
[[sdf_wall.bodies]]
name = "floor"
shape = "stl"
stl = "{stl_dir}/floor.stl"
# Lift the slab so its top face is z = 0.04 (exercises the STL transform).
translate = [0.0, 0.0, 0.04]
stiffness = 1.0e6
damping = 0.0
cutoff = 0.004
""",
    "sphere_stl": COMM + BALLISTIC.replace("{xmin}", "0.04").replace("{xmax}", "0.12") + """
[verify]
case = "sphere_bounce"
v0 = 0.5

[sdf_wall]
[[sdf_wall.bodies]]
name = "sphere"
shape = "stl"
stl = "{stl_dir}/sphere_s4.stl"
stiffness = 1.0e6
damping = 0.0
cutoff = 0.004
""",
    "sphere_analytic": COMM + BALLISTIC.replace("{xmin}", "0.04").replace("{xmax}", "0.12") + """
[verify]
case = "sphere_bounce"
v0 = 0.5

[sdf_wall]
[[sdf_wall.bodies]]
name = "sphere"
shape = "sphere"
center = [0.08, 0.08, 0.0]
radius = 0.05
stiffness = 1.0e6
damping = 0.0
cutoff = 0.004
""",
    # Water column, no boundary particles: the STL floor alone holds it up.
    # k = 1e6 1/s^2 (omega = 1000 rad/s), gamma = 1000 1/s (zeta = 0.5),
    # r0 = spacing / 2 so the bottom lattice row starts exactly at the cutoff.
    "fluid_rest": COMM + """
[domain]
x_low = 0.0
x_high = 0.08
y_low = 0.0
y_high = 0.04
z_low = -0.02
z_high = 0.08
boundary_x = "periodic"
boundary_y = "periodic"
boundary_z = "fixed"

[neighbor]
newton = false
skin_fraction = 1.2
bin_size = 0.016

[gravity]
gx = 0.0
gy = 0.0
gz = -9.81
""" + FLUID + """
[[sph.insert]]
material = "water"
region_min = [0.0, 0.0, 0.0]
region_max = [0.08, 0.04, 0.05]
spacing = 0.005
hydrostatic_init = true

[verify]
case = "fluid_rest"
avg_start_time = 0.2

[sdf_wall]
[[sdf_wall.bodies]]
name = "floor"
shape = "stl"
stl = "{stl_dir}/floor.stl"
stiffness = 1.0e6
damping = 1000.0
cutoff = 0.0025

[[run]]
name = "rest"
steps = 10000
dt = 4.0e-5
""",
}

INT_METRICS = ["n_free"]
FLOAT_METRICS = [
    "total_mass", "px", "py", "pz", "sum_ke", "min_vz", "max_vz", "max_speed",
    "min_distance", "jx", "jy", "jz", "avg_force_z",
]


def parse_metrics(stdout: str) -> dict[str, float]:
    out: dict[str, float] = {}
    for line in stdout.splitlines():
        m = re.match(r"^METRIC\s+(\w+)=(.+)$", line.strip())
        if m and m.group(1) != "case":
            out[m.group(1)] = float(m.group(2))
    return out


def main() -> int:
    mpirun = shutil.which("mpirun") or shutil.which("mpiexec")
    if not mpirun:
        print("FAIL: mpirun/mpiexec not found on PATH")
        return 1
    print("=== building sdf_wall_verify with --features mpi_backend ===", flush=True)
    subprocess.run(
        ["cargo", "build", "--release", "--features", "mpi_backend", "--example", "sdf_wall_verify"],
        cwd=ROOT, check=True,
    )
    binary = ROOT / "target" / "release" / "examples" / "sdf_wall_verify"
    scratch_parent = Path(os.environ.get("TMPDIR", str(HERE)))
    scratch_parent.mkdir(parents=True, exist_ok=True)

    all_ok = True
    rows = []
    refs: dict[str, dict[str, float]] = {}
    with tempfile.TemporaryDirectory(prefix="sdf_wall_mpi_", dir=scratch_parent) as tmp:
        tmp_path = Path(tmp)
        subprocess.run([str(binary), "--write-stl", str(tmp_path)], cwd=ROOT, check=True)
        for case_name, tmpl in CASES.items():
            print(f"\n=== Case: {case_name} ===", flush=True)
            ref = None
            for np_ranks, px, py, pz in RANK_LAYOUTS:
                cfg = tmpl.replace("{stl_dir}", str(tmp_path)).format(px=px, py=py, pz=pz)
                cfg_path = tmp_path / f"{case_name}_np{np_ranks}.toml"
                cfg_path.write_text(cfg, encoding="utf-8")
                cmd = [mpirun, "-np", str(np_ranks), str(binary), str(cfg_path)]
                if np_ranks > 1:
                    cmd[1:1] = ["--oversubscribe"]
                proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
                pass_line = next((l for l in proc.stdout.splitlines() if l.startswith("PASS")), "")
                if proc.returncode != 0:
                    print(proc.stdout[-4000:])
                    print(proc.stderr[-4000:], file=sys.stderr)
                    print(f"  np={np_ranks}: FAIL (exit {proc.returncode})")
                    all_ok = False
                    continue
                m = parse_metrics(proc.stdout)
                max_rel = 0.0
                bad = []
                if ref is None:
                    ref = m
                    refs[case_name] = m
                else:
                    for k in INT_METRICS:
                        if int(m[k]) != int(ref[k]):
                            bad.append(f"{k}({int(m[k])}!={int(ref[k])})")
                    for k in FLOAT_METRICS:
                        diff = abs(m[k] - ref[k])
                        if math.isinf(ref[k]) and math.isinf(m[k]):
                            continue
                        rel = diff / max(abs(ref[k]), 1e-300)
                        if diff > ABS_TOL and rel > REL_TOL:
                            bad.append(f"{k}(diff={diff:.3e},rel={rel:.3e})")
                        if diff > ABS_TOL:
                            max_rel = max(max_rel, rel)
                status = "PASS" if not bad else "FAIL(" + ", ".join(bad) + ")"
                if bad:
                    all_ok = False
                print(f"  np={np_ranks} ({px}x{py}x{pz}): {pass_line}  "
                      f"max_rel_diff_vs_np1={max_rel:.3e} -> {status}", flush=True)
                rows.append({
                    "case": case_name, "ranks": np_ranks, "layout": f"{px}x{py}x{pz}",
                    "n_free": int(m["n_free"]), "min_distance": m["min_distance"],
                    "sum_ke": m["sum_ke"], "pz": m["pz"], "jz": m["jz"],
                    "avg_force_z": m["avg_force_z"], "weight": m.get("weight", 0.0),
                    "case_band": pass_line, "max_rel_diff_vs_np1": max_rel,
                    "mpi_status": "PASS" if not bad else "FAIL",
                })

    # STL vs analytic sphere parity.
    if "sphere_stl" in refs and "sphere_analytic" in refs:
        s, a = refs["sphere_stl"], refs["sphere_analytic"]
        p_in = a["total_mass"] * 0.5
        dp = math.sqrt(sum((s[k] - a[k]) ** 2 for k in ("px", "py", "pz")))
        par = dp / p_in
        band = 2.0 * EPS_N_SUB4
        ok = par <= band
        all_ok &= ok
        print(f"\n=== STL icosphere vs analytic sphere parity ===\n"
              f"  |P_stl - P_analytic| / (M v0) = {par:.4e} (band 2*eps_n = {band:.4e}) -> "
              f"{'PASS' if ok else 'FAIL'}\n"
              f"  min phi: stl {s['min_distance']:.6e}  analytic {a['min_distance']:.6e}")
        rows.append({"case": "sphere_parity", "ranks": 1, "layout": "1x1x1",
                     "n_free": int(s["n_free"]), "min_distance": s["min_distance"] - a["min_distance"],
                     "sum_ke": s["sum_ke"] - a["sum_ke"], "pz": s["pz"] - a["pz"], "jz": s["jz"] - a["jz"],
                     "avg_force_z": 0.0, "weight": 0.0,
                     "case_band": f"|dP|/(M v0)={par:.4e} <= {band:.4e}",
                     "max_rel_diff_vs_np1": 0.0, "mpi_status": "PASS" if ok else "FAIL"})

    (HERE / "plots").mkdir(exist_ok=True)
    with open(HERE / "plots" / "sdf_wall_mpi_invariance.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    if all_ok:
        print("\nPASS: STL/SDF wall cases meet analytic bands, STL-analytic sphere parity, "
              "and are invariant across 1, 2 and 4 MPI ranks")
        return 0
    print("\nFAIL: see above")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
