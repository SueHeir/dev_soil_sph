#!/usr/bin/env python3
"""MPI 1/2/4-rank invariance gate for the free-surface profile plugin.

Builds `free_surface_profile` with `--features mpi_backend`, runs it on
1x1x1, 2x1x1 and 4x1x1 x-decompositions, and compares the full-precision
`raw.txt` dumps (history rows, snapshot profiles, final profile, derived
toe / A_n / arrest time) against the 1-rank run.

Gates:
  * t = 0 (identical lattice state on every layout): history row 0 and the
    initial snapshot must be BIT-IDENTICAL, except kinetic energy (a sum,
    rel <= 1e-13).
  * Row/label structure and mobile-particle count must match exactly.
  * t > 0 (dynamics, where neighbour-sum order differs between layouts):
    lengths/heights abs <= 1e-6 m, max speed and kinetic energy rel <= 1e-4
    -- the same tolerances as examples/column_collapse/mpi_invariance.py.
The maximum observed deviations are written to
plots/free_surface_profile_mpi_invariance.csv.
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
SUMMARY_CSV = HERE / "plots" / "free_surface_profile_mpi_invariance.csv"
LAYOUTS = [(1, 1, 1, 1), (2, 2, 1, 1), (4, 4, 1, 1)]
LEN_ABS_TOL = 1.0e-6
REL_TOL = 1.0e-4
KE0_REL_TOL = 1.0e-13


def make_config(text: str, px: int, out_dir: Path) -> str:
    text = re.sub(r"processors_x\s*=\s*\d+", f"processors_x = {px}", text)
    return re.sub(r'dir\s*=\s*"[^"]*"', f'dir = "{out_dir.as_posix()}"', text)


def parse_raw(path: Path) -> dict:
    hist, snaps, final, derived = [], [], None, None
    for line in path.read_text().splitlines():
        tok = line.split()
        if tok[0] == "HIST":
            hist.append(tok[2:])
        elif tok[0] == "SNAP":
            snaps.append((tok[1], tok[2:]))
        elif tok[0] == "FINAL":
            final = tok[1:]
        elif tok[0] == "DERIVED":
            derived = tok[1:]
    return {"hist": hist, "snaps": snaps, "final": final, "derived": derived}


def rel(a: float, b: float) -> float:
    return abs(a - b) / max(abs(b), 1e-300)


def compare(run: dict, ref: dict) -> tuple[bool, dict]:
    ok = True
    d = {"t0_bit_identical": True, "len_abs": 0.0, "speed_rel": 0.0, "ke_rel": 0.0,
         "ke0_rel": 0.0, "n_bit_identical_t_gt_0": 0, "n_values_t_gt_0": 0}
    if len(run["hist"]) != len(ref["hist"]) or [s[0] for s in run["snaps"]] != [s[0] for s in ref["snaps"]]:
        return False, d
    # history columns: t x_front front_reach h_center h_max max_speed ke
    for k, (r, q) in enumerate(zip(run["hist"], ref["hist"])):
        if r[0] != q[0]:
            ok = False
        for j in (1, 2, 3, 4):
            if k == 0 and r[j] != q[j]:
                d["t0_bit_identical"] = False
            if k > 0:
                d["n_values_t_gt_0"] += 1
                d["n_bit_identical_t_gt_0"] += r[j] == q[j]
            d["len_abs"] = max(d["len_abs"], abs(float(r[j]) - float(q[j])))
        if k == 0 and r[5] != q[5]:
            d["t0_bit_identical"] = False
        if k == 0:
            d["ke0_rel"] = rel(float(r[6]), float(q[6]))
        d["speed_rel"] = max(d["speed_rel"], rel(float(r[5]), float(q[5])) if float(q[5]) > 1e-9 else abs(float(r[5]) - float(q[5])))
        d["ke_rel"] = max(d["ke_rel"], rel(float(r[6]), float(q[6])) if float(q[6]) > 1e-12 else abs(float(r[6]) - float(q[6])))
    for (lab, r), (_, q) in zip(run["snaps"], ref["snaps"]):
        if r[0] != q[0]:
            ok = False
        for a, b in zip(r[1:], q[1:]):
            if lab == "t0" and a != b:
                d["t0_bit_identical"] = False
            if lab != "t0":
                d["n_values_t_gt_0"] += 1
                d["n_bit_identical_t_gt_0"] += a == b
            d["len_abs"] = max(d["len_abs"], abs(float(a) - float(b)))
    rf, qf = run["final"], ref["final"]
    if rf[0] != qf[0]:
        ok = False  # mobile-particle count
    for j in (1, 2, 3):
        d["len_abs"] = max(d["len_abs"], abs(float(rf[j]) - float(qf[j])))
    d["speed_rel"] = max(d["speed_rel"], rel(float(rf[4]), float(qf[4])))
    d["ke_rel"] = max(d["ke_rel"], rel(float(rf[6]), float(qf[6])))
    for a, b in zip(rf[7:], qf[7:]):
        d["len_abs"] = max(d["len_abs"], abs(float(a) - float(b)))
    for j in (0, 1):  # toe [m], A_n [-]
        d["len_abs"] = max(d["len_abs"], abs(float(run["derived"][j]) - float(ref["derived"][j])))
    d["t_arrest_diff"] = abs(float(run["derived"][2]) - float(ref["derived"][2]))
    ok = ok and d["t0_bit_identical"] and d["ke0_rel"] <= KE0_REL_TOL
    ok = ok and d["len_abs"] <= LEN_ABS_TOL and d["speed_rel"] <= REL_TOL and d["ke_rel"] <= REL_TOL
    return ok, d


def main() -> int:
    mpirun = shutil.which("mpirun") or shutil.which("mpiexec")
    if not mpirun:
        print("FAIL: mpirun/mpiexec not found on PATH")
        return 1
    subprocess.run(["cargo", "build", "--release", "--features", "mpi_backend",
                    "--example", "free_surface_profile"], cwd=ROOT, check=True)
    binary = ROOT / "target" / "release" / "examples" / "free_surface_profile"
    base = BASE_CONFIG.read_text(encoding="utf-8")
    scratch = Path(os.environ.get("TMPDIR", str(HERE)))
    scratch.mkdir(parents=True, exist_ok=True)
    runs = {}
    with tempfile.TemporaryDirectory(prefix="fsp_mpi_", dir=scratch) as tmp:
        for np_ranks, px, py, pz in LAYOUTS:
            out = Path(tmp) / f"np{np_ranks}"
            out.mkdir(parents=True)
            cfg = Path(tmp) / f"np{np_ranks}.toml"
            cfg.write_text(make_config(base, px, out), encoding="utf-8")
            print(f"=== np={np_ranks} ({px}x{py}x{pz}) ===", flush=True)
            p = subprocess.run([mpirun, "-np", str(np_ranks), str(binary), str(cfg)],
                               cwd=ROOT, capture_output=True, text=True)
            if p.returncode != 0:
                print(p.stdout)
                print(p.stderr, file=sys.stderr)
                print(f"FAIL: np={np_ranks} exited {p.returncode}")
                return 1
            print("\n".join(l for l in p.stdout.splitlines() if l.startswith("free_surface_profile")))
            runs[np_ranks] = parse_raw(out / "raw.txt")
    all_ok = True
    SUMMARY_CSV.parent.mkdir(parents=True, exist_ok=True)
    with SUMMARY_CSV.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["np", "history_rows", "snapshots", "n_mobile", "t0_bit_identical", "ke0_rel",
                    "bit_identical_values_t_gt_0", "len_abs_max_m", "speed_rel_max", "ke_rel_max",
                    "t_arrest_diff_s", "status"])
        for np_ranks, *_ in LAYOUTS:
            ok, d = compare(runs[np_ranks], runs[1])
            all_ok &= ok
            status = "PASS" if ok else "FAIL"
            w.writerow([np_ranks, len(runs[np_ranks]["hist"]), len(runs[np_ranks]["snaps"]),
                        runs[np_ranks]["final"][0], d["t0_bit_identical"], f"{d['ke0_rel']:.3e}",
                        f"{d['n_bit_identical_t_gt_0']}/{d['n_values_t_gt_0']}",
                        f"{d['len_abs']:.3e}", f"{d['speed_rel']:.3e}", f"{d['ke_rel']:.3e}",
                        f"{d.get('t_arrest_diff', 0.0):.3e}", status])
            print(f"np={np_ranks} vs np=1: t0 bit-identical={d['t0_bit_identical']} "
                  f"ke0_rel={d['ke0_rel']:.2e} bit-identical(t>0)={d['n_bit_identical_t_gt_0']}/"
                  f"{d['n_values_t_gt_0']} len_abs={d['len_abs']:.3e} m "
                  f"speed_rel={d['speed_rel']:.3e} ke_rel={d['ke_rel']:.3e} -> {status}")
    if all_ok:
        print("PASS: free-surface profile plugin is invariant across 1, 2 and 4 MPI ranks")
        return 0
    print("FAIL: free-surface profile plugin MPI 1/2/4-rank invariance exceeded tolerance")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
