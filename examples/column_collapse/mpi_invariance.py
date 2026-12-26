#!/usr/bin/env python3
"""MPI 1/2/4-rank invariance gate for granular column collapse (config_a).

Builds `column_collapse` with `--features mpi_backend`, always runs the 1-, 2-, and
4-rank x-decompositions (`1x1x1`, `2x1x1`, `4x1x1`) of `config_a.toml`, and compares:

- every particle field at step 4000, while round-off differences are still tiny;
- the final deposit profile, run-out, height, front reach and granular temperature.

The final maximum speed is reported but not gated: round-off grows exponentially in the
collapse, so one rank with a 1e-34 m/s nudge differs from itself as much as two ranks do.
Whether the deposit matches the experiments is judged by `sweep.py`, not here, so a case
that finishes outside its reference band still has its ranks compared.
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
TEMP_REL_TOL = 1.0e-4       # relative (or 1e-12 abs)
STATE_STEP = 4000
STATE_REL_TOL = 1.0e-12     # of the largest value in the same group of columns
# Columns of `state_r<rank>.csv` after the tag: position, velocity, force, density,
# temperature, pressure, deviatoric stress. A component that vanishes by symmetry is
# round-off, so it is judged against its whole vector.
STATE_GROUPS = [(0, 3), (3, 6), (6, 9), (9, 10), (10, 11), (11, 12), (12, 18)]

# `column_collapse` exits 0 inside and 1 outside its reference band; anything else is a crash.
FINISHED_EXIT_CODES = (0, 1)


def make_config(base_text: str, px: int, py: int, pz: int, out_dir: Path) -> str:
    text = re.sub(r"processors_x\s*=\s*\d+", f"processors_x = {px}", base_text)
    text = re.sub(r"processors_y\s*=\s*\d+", f"processors_y = {py}", text)
    text = re.sub(r"processors_z\s*=\s*\d+", f"processors_z = {pz}", text)
    text = re.sub(r'dir\s*=\s*"[^"]*"', f'dir = "{out_dir.as_posix()}"', text)
    # Disable trajectory dumps during the invariance gate to keep I/O fast and
    # avoid multi-rank dump file collisions.
    text = re.sub(r"interval\s*=\s*\d+", "interval = 0", text)
    return f"{text}\n[validation]\nstate_step = {STATE_STEP}\n"


def load_state(out_dir: Path, ranks: int) -> dict[int, list[float]]:
    """Merge the per-rank `state_r<rank>.csv` files into tag -> field values."""
    state: dict[int, list[float]] = {}
    for rank in range(ranks):
        with (out_dir / f"state_r{rank}.csv").open(newline="", encoding="utf-8") as handle:
            for row in list(csv.reader(handle))[1:]:
                tag = int(row[0])
                if tag in state:
                    raise RuntimeError(f"tag {tag} is owned by two ranks")
                state[tag] = [float(value) for value in row[1:]]
    return state


def state_difference(ref: dict[int, list[float]], other: dict[int, list[float]]) -> float:
    """Largest difference in any group of columns, relative to its largest value."""
    if not ref or ref.keys() != other.keys():
        return math.inf
    worst = 0.0
    for lo, hi in STATE_GROUPS:
        scale = max(abs(x) for values in ref.values() for x in values[lo:hi])
        diffs = [
            abs(a - b)
            for tag, values in ref.items()
            for a, b in zip(values[lo:hi], other[tag][lo:hi], strict=True)
        ]
        if scale == 0.0 or not all(math.isfinite(d) for d in diffs):
            return math.inf
        worst = max(worst, max(diffs) / scale)
    return worst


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
    states: dict[int, dict[int, list[float]]] = {}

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
            if proc.returncode not in FINISHED_EXIT_CODES or "result ===" not in proc.stdout:
                print(proc.stdout)
                print(proc.stderr, file=sys.stderr)
                print(f"FAIL: MPI np={np_ranks} exited with {proc.returncode}")
                return 1

            metrics = parse_stdout(proc.stdout)
            prof = load_profile(out_dir / "profile.csv")
            profiles[np_ranks] = prof
            states[np_ranks] = load_state(out_dir, np_ranks)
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
            f"state_rel_diff_step{STATE_STEP}_vs_1",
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
            state_diff = state_difference(states[1], states[np_ranks])
            t_diff = abs(float(row["max_t"]) - float(ref["max_t"]))
            t_ok = t_diff <= max(1.0e-12, TEMP_REL_TOL * max(float(ref["max_t"]), 1.0e-12))

            ok = (
                int(row["n_fluid"]) == int(ref["n_fluid"])
                and prof_diff <= PROFILE_LINF_TOL
                and front_diff <= METRIC_ABS_TOL
                and hmax_diff <= METRIC_ABS_TOL
                and runout_diff <= METRIC_ABS_TOL
                and height_diff <= METRIC_ABS_TOL
                and state_diff <= STATE_REL_TOL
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
                f"{state_diff:.3e}",
                status,
                f"{platform.machine()} {platform.system()}",
            ])
            print(
                f"np={np_ranks} vs np=1: profile_Linf={prof_diff:.3e} m, "
                f"front_diff={front_diff:.3e} m, h_max_diff={hmax_diff:.3e} m, "
                f"T_diff={t_diff:.3e}, state_rel_diff(step {STATE_STEP})={state_diff:.1e} "
                f"-> {status}; max speed differs by {speed_diff:.3e} m/s (not gated)"
            )

    if all_ok:
        print("PASS: column_collapse config_a is invariant across 1, 2, and 4 MPI ranks")
        return 0
    print("FAIL: column_collapse MPI 1/2/4-rank invariance exceeded tolerance")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
