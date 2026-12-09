#!/usr/bin/env python3
"""Regenerate the STL-sphere parity convergence plot for `soil_sph_sdf_wall`.

Runs the crate's unit parity gates (`cargo test --release -p soil_sph_sdf_wall
-- --nocapture`), parses the per-subdivision errors they print, and writes

- plots/sphere_parity_convergence.csv
- plots/sphere_parity_convergence.png

The plot shows, versus icosphere subdivision level, the max |phi_STL - phi_exact|
next to its rigorous sagitta bound, the max facet-normal angle error eps_n, and
the elastic-bounce exit-velocity parity |dv|/v0 next to its 2*eps_n band.

Then (unless --no-mpi) runs mpi_invariance.py for the in-app 1/2/4-rank gate.

    uv run --with matplotlib python examples/sdf_wall_verify/sweep.py [--no-mpi]
"""

from __future__ import annotations

import csv
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def main() -> int:
    proc = subprocess.run(
        ["cargo", "test", "--release", "-p", "soil_sph_sdf_wall", "--", "--nocapture", "--test-threads=1"],
        cwd=ROOT, capture_output=True, text=True,
    )
    out = proc.stdout + proc.stderr
    if proc.returncode != 0:
        print(out)
        print("FAIL: soil_sph_sdf_wall unit parity gates")
        return 1
    sdf = {}
    for m in re.finditer(r"icosphere sub=(\d+): max\|Δφ\|=(\S+) \(sagitta bound (\S+)\), max normal angle=(\S+) rad", out):
        sdf[int(m.group(1))] = (float(m.group(2)), float(m.group(3)), float(m.group(4)))
    bounce = {}
    for m in re.finditer(r"sphere bounce sub=(\d+): max \|Δv_exit\|/v0 = (\S+) ", out):
        bounce[int(m.group(1))] = float(m.group(2))

    plots = HERE / "plots"
    plots.mkdir(exist_ok=True)
    rows = []
    for s in sorted(sdf):
        ed, sag, en = sdf[s]
        rows.append({"subdivision": s, "facets": 20 * 4**s, "max_dphi_m": ed, "sagitta_bound_m": sag,
                     "max_normal_err_rad": en, "bounce_dv_over_v0": bounce.get(s, float("nan")),
                     "bounce_band_2eps": 2 * en})
    with open(plots / "sphere_parity_convergence.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(r)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    s = [r["subdivision"] for r in rows]
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    ax[0].semilogy(s, [r["max_dphi_m"] for r in rows], "o-", label=r"max $|\phi_{STL}-\phi_{exact}|$")
    ax[0].semilogy(s, [r["sagitta_bound_m"] for r in rows], "k--", label="sagitta bound (rigorous)")
    ax[0].set_xlabel("icosphere subdivision"); ax[0].set_ylabel("m")
    ax[0].set_title("SDF distance parity (R = 0.05 m)"); ax[0].legend()
    ax[1].semilogy(s, [r["max_normal_err_rad"] for r in rows], "s-", label=r"max normal error $\varepsilon_n$ (rad)")
    sb = [x for x in s if x in bounce]
    ax[1].semilogy(sb, [bounce[x] for x in sb], "o-", label=r"bounce $|\Delta v|/v_0$")
    ax[1].semilogy(sb, [2 * sdf[x][2] for x in sb], "k--", label=r"band $2\varepsilon_n$")
    ax[1].set_xlabel("icosphere subdivision"); ax[1].set_title("Normal and elastic-bounce parity")
    ax[1].legend()
    fig.tight_layout()
    fig.savefig(plots / "sphere_parity_convergence.png", dpi=130)
    print(f"wrote {plots / 'sphere_parity_convergence.png'}")

    if "--no-mpi" in sys.argv:
        return 0
    return subprocess.run([sys.executable, str(HERE / "mpi_invariance.py")], cwd=ROOT).returncode


if __name__ == "__main__":
    raise SystemExit(main())
