#!/usr/bin/env python3
"""Run the dev_soil_sph validation and verification suites.

Follows the DIRT `examples/ci_validation.py` pattern:
- `--suite smoke`: green no-MPI validation & verification sweeps (the fast tier;
                   `sdf_wall_verify/sweep.py` runs here with `--no-mpi`)
- `--suite full`:  all green gates including the MPI 1/2/4-rank invariance gate
- `--suite all`:   includes the documented honest-FAIL `column_collapse/sweep.py`
                   (exits non-zero while `a=1` deposit height remains `0.69 < 0.75`)
- `--list`:        lists selected drivers, documented exclusions, and manifest accounting

Every `examples/**/sweep.py` must be registered in a green tier or in
`DOCUMENTED_EXCLUSIONS`; otherwise the manifest check exits 2 and names each
UNLISTED driver.

Demoted demos (`conduction_test`, `defluidization`, `haff_cooling`, `shear_heating`)
do not have `sweep.py` drivers and are intentionally excluded from external validation.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]

Sweep = tuple[str, tuple[str, ...]]

# Green no-MPI validation & verification drivers.
SMOKE_SWEEPS: list[Sweep] = [
    ("examples/rest_state/sweep.py", ()),
    ("examples/hydrostatic_column/sweep.py", ()),
    ("examples/simple_shear_mu_i/sweep.py", ()),
    ("examples/footpad/sweep.py", ()),
    # Verification (examples/VERIFICATION.md §5): STL/SDF-wall unit parity gates
    # + sagitta-bound convergence plot. Its in-app 1/2/4-rank gate is run in
    # MPI_SWEEPS below, so the no-MPI tier skips it with --no-mpi.
    ("examples/sdf_wall_verify/sweep.py", ("--no-mpi",)),
    # Validation (examples/VALIDATION.md, open Inlet/Outlet buffers): plane
    # Poiseuille through Tafuni (2018) open buffers, serial, ~1 min.
    ("examples/bench_open_channel_poiseuille/sweep.py", ()),
]

# Green MPI verification drivers (require OpenMPI / `--features mpi_backend`).
MPI_SWEEPS: list[Sweep] = [
    ("examples/column_collapse/mpi_invariance.py", ()),
    ("examples/free_surface_profile/mpi_invariance.py", ()),
    ("examples/sdf_wall_verify/mpi_invariance.py", ()),
    ("examples/bench_open_channel_poiseuille/mpi_invariance.py", ()),
]

# All green gates (no-MPI + MPI).
FULL_SWEEPS: list[Sweep] = [
    *SMOKE_SWEEPS,
    *MPI_SWEEPS,
]

# Documented exclusions from green CI (still runnable via `--suite all`).
DOCUMENTED_EXCLUSIONS: dict[str, str] = {
    "examples/column_collapse/sweep.py": (
        "documented honest FAIL in examples/VALIDATION.md (a=1 deposit height "
        "0.69 < 0.75); retained outside green CI so it cannot be mistaken for a "
        "regression (run with --suite all or directly)"
    ),
    "examples/bench_lube2005_granular_collapse/sweep.py": (
        "documented honest FAIL in examples/VALIDATION.md (7/8 cases PASS; a=0.5 "
        "6-layer shallow column misses runout 0.458 < 0.510 and t_inf 2.931 > 2.917); "
        "retained outside green CI (run with --suite all or directly)"
    ),
    "examples/bench_spheric_test2/sweep.py": (
        "documented honest FAIL in examples/VALIDATION.md (H1-H4 wave gauges, "
        "arrivals, and zero-g negctl PASS; P1-P8 acoustic ringing, wall leakage, "
        "and fine-res t=3.94s AV=0 instability FAIL); retained outside green CI"
    ),
    "examples/bench_dualsphysics_floating_box/sweep.py": (
        "documented honest FAIL in examples/VALIDATION.md (heave amplitude/phase, "
        "mass and rigidity PASS; pitch amplitude -31..-38%, surge drift, still-water "
        "pitch control FAIL); multi-hour MPI runs, retained outside green CI"
    ),
    "examples/bench_cylinder_re100/sweep.py": (
        "marginal PASS in examples/VALIDATION.md (C_D 1.637 vs ceiling 1.65, "
        "~21% above references, no resolution trend; first submission FAIL); "
        "two ~1.6 h 8-rank MPI runs, retained outside green CI"
    ),
}

# Full skeptic-facing suite including the documented honest-FAIL sweeps.
ALL_SWEEPS: list[Sweep] = [
    *FULL_SWEEPS,
    ("examples/column_collapse/sweep.py", ()),
    ("examples/bench_lube2005_granular_collapse/sweep.py", ()),
    ("examples/bench_spheric_test2/sweep.py", ()),
    ("examples/bench_dualsphysics_floating_box/sweep.py", ()),
    ("examples/bench_cylinder_re100/sweep.py", ("--cases", "h20,d12h20")),
]


def format_sweep(sweep: Sweep) -> str:
    path, extra_args = sweep
    if extra_args:
        return " ".join((path, *extra_args))
    return path


def sweep_paths(sweeps: list[Sweep]) -> set[str]:
    return {path for path, _ in sweeps}


def discover_sweeps() -> set[str]:
    return {
        path.relative_to(REPO_ROOT).as_posix()
        for path in (REPO_ROOT / "examples").rglob("sweep.py")
    }


def validate_manifest() -> bool:
    discovered = discover_sweeps()
    run_paths = {p for p in sweep_paths(FULL_SWEEPS) if p.endswith("/sweep.py")}
    excluded_paths = set(DOCUMENTED_EXCLUSIONS)
    accounted = run_paths | excluded_paths

    missing = sorted(discovered - accounted)
    stale = sorted(accounted - discovered)
    duplicate_runs = sorted(
        path
        for path in sweep_paths(FULL_SWEEPS)
        if sum(1 for sweep_path, _ in FULL_SWEEPS if sweep_path == path) > 1
    )

    if not missing and not stale and not duplicate_runs:
        return True

    print("CI validation manifest is inconsistent (examples/ci_validation.py):")
    for path in missing:
        print(
            f"  UNLISTED {path}: this sweep.py is in neither a green tier "
            "(SMOKE_SWEEPS / MPI_SWEEPS) nor DOCUMENTED_EXCLUSIONS; register it "
            "in the tier matching its VALIDATION.md / VERIFICATION.md entry"
        )
    for path in stale:
        print(f"  STALE {path}: listed in the manifest but no such sweep.py exists")
    for path in duplicate_runs:
        print(f"  DUPLICATE {path}: listed more than once in FULL_SWEEPS")
    return False


def resolve_python_cmd() -> list[str]:
    bench_py = os.environ.get("BENCH_PYTHON")
    if bench_py:
        return [bench_py]
    probe = subprocess.run(
        [sys.executable, "-c", "import matplotlib"],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=False,
    )
    if probe.returncode == 0:
        return [sys.executable]
    if shutil.which("uv"):
        return ["uv", "run", "--quiet", "--with", "matplotlib", "python3"]
    return [sys.executable]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--suite",
        choices=("smoke", "full", "all"),
        default="smoke",
        help="validation suite to run: smoke (green no-MPI), full (all green incl. MPI), all (incl. honest-FAIL)",
    )
    parser.add_argument(
        "--list",
        action="store_true",
        help="list selected drivers, documented exclusions, and manifest accounting",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    if args.suite == "smoke":
        sweeps = SMOKE_SWEEPS
    elif args.suite == "full":
        sweeps = FULL_SWEEPS
    else:
        sweeps = ALL_SWEEPS

    if not validate_manifest():
        return 2

    if args.list:
        for sweep in sweeps:
            print(format_sweep(sweep))
        print("\nDocumented exclusions from green CI:")
        for sweep, reason in DOCUMENTED_EXCLUSIONS.items():
            print(f"{sweep}: {reason}")
        green_sweep_py = sum(1 for p, _ in FULL_SWEEPS if p.endswith("/sweep.py"))
        n_mpi = len(MPI_SWEEPS)
        print(
            "\nAccounting: "
            f"{green_sweep_py} green sweep.py + {len(DOCUMENTED_EXCLUSIONS)} excluded = "
            f"{len(discover_sweeps())} discovered sweep.py drivers "
            f"(+ {n_mpi} MPI invariance driver{'s' if n_mpi != 1 else ''})"
        )
        return 0

    py_cmd = resolve_python_cmd()
    timeout_s = int(os.environ.get("SPH_CI_BENCH_TIMEOUT", "1800"))
    failures: list[str] = []

    print(f"dev_soil_sph CI validation ({args.suite}):")
    for sweep in sweeps:
        sweep_path, extra_args = sweep
        print(f"  RUN {format_sweep(sweep)}")
        try:
            proc = subprocess.run(
                [*py_cmd, sweep_path, *extra_args],
                cwd=REPO_ROOT,
                timeout=timeout_s,
                check=False,
            )
        except subprocess.TimeoutExpired:
            print(f"  TIMEOUT {format_sweep(sweep)} after {timeout_s}s")
            failures.append(f"{format_sweep(sweep)} (timeout)")
            continue

        if proc.returncode == 0:
            print(f"  PASS {format_sweep(sweep)}")
        else:
            print(f"  FAIL {format_sweep(sweep)} exit={proc.returncode}")
            failures.append(f"{format_sweep(sweep)} (exit {proc.returncode})")

    if args.suite != "all":
        print("\nDocumented exclusions from green CI:")
        for sweep, reason in DOCUMENTED_EXCLUSIONS.items():
            print(f"  SKIP {sweep}: {reason}")

    if failures:
        print("\nCI VALIDATION FAILED")
        for failure in failures:
            print(f"  {failure}")
        return 1

    print("\nCI VALIDATION PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
