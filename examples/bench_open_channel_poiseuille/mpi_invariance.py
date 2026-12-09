#!/usr/bin/env python3
"""1/2/4-rank MPI invariance gate for Tafuni et al. (2018) open-channel Poiseuille flow.

Builds `bench_open_channel_poiseuille` with `--features mpi_backend`, runs 1-, 2-,
and 4-rank x-decompositions (`1x1x1`, `2x1x1`, `4x1x1`) of `config.toml` with active
dynamic particle spawning at the inlet and removal at the outlet, and verifies
invariance of particle counts, spawn/remove counts, velocity L2 error, axial pressure
gradient, peak velocity, and kinetic energy across rank counts.
"""

from __future__ import annotations

import csv
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASE_CONFIG = HERE / "config.toml"
SUMMARY_CSV = HERE / "plots" / "open_channel_poiseuille_mpi_invariance.csv"

RANK_LAYOUTS = [
    (1, 1, 1, 1),
    (2, 2, 1, 1),
    (4, 4, 1, 1),
]

VEL_L2_TOL = 1.0e-6
DPDX_ABS_TOL = 1.0e-4   # Pa/m (~1e-6 relative to 120 Pa/m)
VMAX_ABS_TOL = 1.0e-8   # m/s
KE_REL_TOL = 1.0e-6


def make_config(base_text: str, px: int, py: int, pz: int, out_dir: Path) -> str:
    text = re.sub(r"processors_x\s*=\s*\d+", f"processors_x = {px}", base_text)
    text = re.sub(r"processors_y\s*=\s*\d+", f"processors_y = {py}", text)
    text = re.sub(r"processors_z\s*=\s*\d+", f"processors_z = {pz}", text)
    text = re.sub(r'out_dir\s*=\s*"[^"]*"', f'out_dir = "{out_dir.as_posix()}"', text)
    return text


def parse_metrics(stdout: str) -> dict[str, float]:
    keys = [
        "n_fluid",
        "total_spawned",
        "total_removed",
        "vel_rel_l2",
        "v_max_meas",
        "dp_dx_meas",
        "dp_dx_rel_err",
        "sum_ke",
    ]
    out: dict[str, float] = {}
    for k in keys:
        m = re.search(rf"{k}:\s+([0-9eE.+\-]+)", stdout)
        if not m:
            raise RuntimeError(f"failed to parse {k} from output:\n{stdout}")
        out[k] = float(m.group(1))
    return out


def main() -> int:
    mpirun = shutil.which("mpirun") or shutil.which("mpiexec")
    if not mpirun:
        print("FAIL: mpirun/mpiexec not found on PATH")
        return 1

    print("=== building bench_open_channel_poiseuille with --features mpi_backend ===", flush=True)
    subprocess.run(
        [
            "cargo",
            "build",
            "--release",
            "--features",
            "mpi_backend",
            "--example",
            "bench_open_channel_poiseuille",
        ],
        cwd=ROOT,
        check=True,
    )
    binary = ROOT / "target" / "release" / "examples" / "bench_open_channel_poiseuille"
    base_text = BASE_CONFIG.read_text(encoding="utf-8")

    scratch_parent = Path(os.environ.get("TMPDIR", str(HERE)))
    scratch_parent.mkdir(parents=True, exist_ok=True)
    results: list[dict[str, float | int | str]] = []

    with tempfile.TemporaryDirectory(prefix="mpi_ob_inv_", dir=scratch_parent) as tmp:
        tmp_path = Path(tmp)
        for np_ranks, px, py, pz in RANK_LAYOUTS:
            out_dir = tmp_path / f"np{np_ranks}"
            out_dir.mkdir(parents=True, exist_ok=True)
            cfg_path = tmp_path / f"config_np{np_ranks}.toml"
            cfg_path.write_text(make_config(base_text, px, py, pz, out_dir), encoding="utf-8")

            cmd = [mpirun, "-np", str(np_ranks), str(binary), str(cfg_path)]
            print(f"=== MPI np={np_ranks} ({px}x{py}x{pz}) ===", flush=True)
            proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
            if proc.returncode != 0:
                print(proc.stdout)
                print(proc.stderr, file=sys.stderr)
                print(f"FAIL: MPI np={np_ranks} exited with {proc.returncode}")
                return 1

            m = parse_metrics(proc.stdout)
            results.append({"np": np_ranks, "layout": f"{px}x{py}x{pz}", **m})
            print(
                f"  n_fluid={int(m['n_fluid'])} spawned={int(m['total_spawned'])} "
                f"removed={int(m['total_removed'])} vel_l2={m['vel_rel_l2']:.6e} "
                f"dp_dx={m['dp_dx_meas']:.6f} v_max={m['v_max_meas']:.8e} "
                f"sum_ke={m['sum_ke']:.8e}",
                flush=True,
            )

    ref = results[0]
    all_ok = True
    SUMMARY_CSV.parent.mkdir(parents=True, exist_ok=True)
    with SUMMARY_CSV.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow([
            "np",
            "layout",
            "n_fluid",
            "total_spawned",
            "total_removed",
            "vel_rel_l2",
            "dp_dx_meas",
            "v_max_meas",
            "sum_ke",
            "vel_l2_diff_vs_1",
            "dp_dx_diff_vs_1",
            "ke_rel_diff_vs_1",
            "status",
        ])
        for row in results:
            dv = abs(float(row["vel_rel_l2"]) - float(ref["vel_rel_l2"]))
            dp = abs(float(row["dp_dx_meas"]) - float(ref["dp_dx_meas"]))
            dvm = abs(float(row["v_max_meas"]) - float(ref["v_max_meas"]))
            dke = abs(float(row["sum_ke"]) - float(ref["sum_ke"])) / max(abs(float(ref["sum_ke"])), 1e-30)
            ok = (
                int(row["n_fluid"]) == int(ref["n_fluid"])
                and int(row["total_spawned"]) == int(ref["total_spawned"])
                and int(row["total_removed"]) == int(ref["total_removed"])
                and dv <= VEL_L2_TOL
                and dp <= DPDX_ABS_TOL
                and dvm <= VMAX_ABS_TOL
                and dke <= KE_REL_TOL
            )
            if not ok:
                all_ok = False
            status = "PASS" if ok else "FAIL"
            writer.writerow([
                row["np"],
                row["layout"],
                int(row["n_fluid"]),
                int(row["total_spawned"]),
                int(row["total_removed"]),
                f"{float(row['vel_rel_l2']):.8e}",
                f"{float(row['dp_dx_meas']):.8f}",
                f"{float(row['v_max_meas']):.8e}",
                f"{float(row['sum_ke']):.8e}",
                f"{dv:.3e}",
                f"{dp:.3e}",
                f"{dke:.3e}",
                status,
            ])

    print(f"Wrote {SUMMARY_CSV}")
    if all_ok:
        print("OPEN-CHANNEL POISEUILLE MPI INVARIANCE: PASS")
        return 0
    print("OPEN-CHANNEL POISEUILLE MPI INVARIANCE: FAIL")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
