#!/usr/bin/env python3
"""MPI 1/2/4-rank invariance gate for granular column collapse (config_a).

Builds `column_collapse` with `--features mpi_backend`, runs 1-, 2-, and 4-rank
x-decompositions (`1x1x1`, `2x1x1`, `4x1x1`) of `config_a.toml`, and verifies
that the deposit profile, run-out, height, front reach, fluid particle count,
max speed, and max granular temperature are invariant across rank counts.
"""

from __future__ import annotations

import csv
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASE_CONFIG = HERE / "config_a.toml"
SUMMARY_CSV = HERE / "plots" / "column_collapse_mpi_invariance.csv"

RANK_LAYOUTS = [
    (1, 1, 1, 1),
    (2, 2, 1, 1),
    (4, 4, 1, 1),
]

# Tight MPI domain-decomposition invariance tolerances (allows only floating-
# point summation-order differences in neighbor sums).
PROFILE_LINF_TOL = 1.0e-6   # m
METRIC_ABS_TOL = 1.0e-6     # m or dimensionless
SPEED_REL_TOL = 1.0e-4      # relative (or 1e-9 abs)
TEMP_REL_TOL = 1.0e-4       # relative (or 1e-12 abs)


def make_config(base_text: str, px: int, py: int, pz: int, out_dir: Path) -> str:
    text = re.sub(r"processors_x\s*=\s*\d+", f"processors_x = {px}", base_text)
    text = re.sub(r"processors_y\s*=\s*\d+", f"processors_y = {py}", text)
    text = re.sub(r"processors_z\s*=\s*\d+", f"processors_z = {pz}", text)
    text = re.sub(r'dir\s*=\s*"[^"]*"', f'dir = "{out_dir.as_posix()}"', text)
    # Disable trajectory dumps during the invariance gate to keep I/O fast and
    # avoid multi-rank dump file collisions.
    text = re.sub(r"interval\s*=\s*\d+", "interval = 0", text)
    return text


def parse_stdout(stdout: str) -> dict[str, float]:
    patterns = {
        "n_fluid": r"fluid particles:\s+(\d+)",
        "toe": r"runout toe \(h≥[^)]+\):\s+([0-9eE.+\-]+)",
        "front_reach": r"front reach \(max\|x\|\):\s+([0-9eE.+\-]+)",
        "runout_n": r"normalized runout \(L∞−L0\)/L0:\s+([0-9eE.+\-]+)",
        "height_n": r"normalized height\s+H∞/L0:\s+([0-9eE.+\-]+)",
        "h_max": r"h_max=([0-9eE.+\-]+)",
        "max_speed": r"max fluid speed:\s+([0-9eE.+\-]+)",
        "max_t": r"max granular T:\s+([0-9eE.+\-]+)",
    }
    parsed: dict[str, float] = {}
    for key, pat in patterns.items():
        m = re.search(pat, stdout)
        if not m:
            raise RuntimeError(f"failed to parse '{key}' from column_collapse output:\n{stdout}")
        parsed[key] = float(m.group(1))
    return parsed


def load_profile(path: Path) -> list[tuple[float, float]]:
    rows = []
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            rows.append((float(row["x"]), float(row["h"])))
    return rows


def main() -> int:
    mpirun = shutil.which("mpirun") or shutil.which("mpiexec")
    if not mpirun:
        print("FAIL: mpirun/mpiexec not found on PATH")
        return 1

    print("=== building column_collapse with --features mpi_backend ===", flush=True)
    subprocess.run(
        [
            "cargo",
            "build",
            "--release",
            "--features",
            "mpi_backend",
            "--example",
            "column_collapse",
        ],
        cwd=ROOT,
        check=True,
    )
    binary = ROOT / "target" / "release" / "examples" / "column_collapse"
    base_text = BASE_CONFIG.read_text(encoding="utf-8")

    # Put scratch configs/outputs in $TMPDIR if set, else under the repo worktree
    # (never in /tmp).
    scratch_parent = Path(os.environ.get("TMPDIR", str(HERE)))
    scratch_parent.mkdir(parents=True, exist_ok=True)
    results: list[dict[str, float | int | str]] = []
    profiles: dict[int, list[tuple[float, float]]] = {}

    with tempfile.TemporaryDirectory(prefix="mpi_inv_", dir=scratch_parent) as tmp:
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

            metrics = parse_stdout(proc.stdout)
            prof = load_profile(out_dir / "profile.csv")
            profiles[np_ranks] = prof
            results.append({"np": np_ranks, "layout": f"{px}x{py}x{pz}", **metrics})
            print(
                f"  n_fluid={int(metrics['n_fluid'])} runout_n={metrics['runout_n']:.2f} "
                f"height_n={metrics['height_n']:.2f} front_reach={metrics['front_reach']:.6f} "
                f"h_max={metrics['h_max']:.6f} max_speed={metrics['max_speed']:.3e} "
                f"max_t={metrics['max_t']:.3e}",
                flush=True,
            )

    ref = results[0]
    ref_prof = profiles[1]
    all_ok = True
    SUMMARY_CSV.parent.mkdir(parents=True, exist_ok=True)
    with SUMMARY_CSV.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow([
            "np",
            "layout",
            "n_fluid",
            "runout_n",
            "height_n",
            "front_reach",
            "h_max",
            "max_speed",
            "max_t",
            "profile_linf_diff_vs_1",
            "front_reach_diff_vs_1",
            "h_max_diff_vs_1",
            "status",
            "host",
        ])
        for row in results:
            np_ranks = int(row["np"])
            prof = profiles[np_ranks]
            prof_diff = max(abs(a[1] - b[1]) for a, b in zip(prof, ref_prof))
            front_diff = abs(float(row["front_reach"]) - float(ref["front_reach"]))
            hmax_diff = abs(float(row["h_max"]) - float(ref["h_max"]))
            runout_diff = abs(float(row["runout_n"]) - float(ref["runout_n"]))
            height_diff = abs(float(row["height_n"]) - float(ref["height_n"]))
            speed_diff = abs(float(row["max_speed"]) - float(ref["max_speed"]))
            speed_ok = speed_diff <= max(1.0e-9, SPEED_REL_TOL * max(float(ref["max_speed"]), 1.0e-12))
            t_diff = abs(float(row["max_t"]) - float(ref["max_t"]))
            t_ok = t_diff <= max(1.0e-12, TEMP_REL_TOL * max(float(ref["max_t"]), 1.0e-12))

            ok = (
                int(row["n_fluid"]) == int(ref["n_fluid"])
                and prof_diff <= PROFILE_LINF_TOL
                and front_diff <= METRIC_ABS_TOL
                and hmax_diff <= METRIC_ABS_TOL
                and runout_diff <= METRIC_ABS_TOL
                and height_diff <= METRIC_ABS_TOL
                and speed_ok
                and t_ok
            )
            if not ok:
                all_ok = False
            status = "PASS" if ok else "FAIL"
            writer.writerow([
                np_ranks,
                row["layout"],
                int(row["n_fluid"]),
                f"{float(row['runout_n']):.6f}",
                f"{float(row['height_n']):.6f}",
                f"{float(row['front_reach']):.6f}",
                f"{float(row['h_max']):.6f}",
                f"{float(row['max_speed']):.6e}",
                f"{float(row['max_t']):.6e}",
                f"{prof_diff:.3e}",
                f"{front_diff:.3e}",
                f"{hmax_diff:.3e}",
                status,
                f"{platform.node()} ({platform.machine()}, {platform.system()})",
            ])
            print(
                f"np={np_ranks} vs np=1: profile_Linf={prof_diff:.3e} m, "
                f"front_diff={front_diff:.3e} m, h_max_diff={hmax_diff:.3e} m, "
                f"speed_diff={speed_diff:.3e}, T_diff={t_diff:.3e} -> {status}"
            )

    if all_ok:
        print("PASS: column_collapse config_a is invariant across 1, 2, and 4 MPI ranks")
        return 0
    print("FAIL: column_collapse MPI 1/2/4-rank invariance exceeded tolerance")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
