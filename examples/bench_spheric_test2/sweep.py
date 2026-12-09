#!/usr/bin/env python3
"""Run the SPHERIC Benchmark Test #2 (Kleefsman et al. 2005 / MARIN) 3-D dam-break
validation sweep across coarse/medium/fine resolutions plus the zero-g negative
control, regenerate plots and CSV summary, and exit non-zero if any gate fails.
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]

DEFAULT_CASES = [
    ("config_coarse.toml", 4),
    ("config_medium.toml", 4),
    ("config_fine.toml", 6),
    ("config_negctl.toml", 4),
]


def main() -> int:
    parser = argparse.ArgumentParser(description="Run SPHERIC Test 2 WCSPH validation sweep")
    parser.add_argument(
        "--plot-only",
        action="store_true",
        help="Skip simulations and regenerate plots/verdicts from existing data/*.csv",
    )
    parser.add_argument(
        "--cases",
        nargs="*",
        default=None,
        help="Subset of config filenames to run (default: all 4 configs)",
    )
    args = parser.parse_args()

    if not args.plot_only:
        mpirun = shutil.which("mpirun") or shutil.which("mpiexec")
        if not mpirun:
            print("FAIL: mpirun/mpiexec not found on PATH")
            return 1

        print("=== Building bench_spheric_test2 (--release --features mpi_backend) ===", flush=True)
        subprocess.run(
            [
                "cargo",
                "build",
                "--release",
                "--features",
                "mpi_backend",
                "--example",
                "bench_spheric_test2",
            ],
            cwd=ROOT,
            check=True,
        )
        binary = ROOT / "target" / "release" / "examples" / "bench_spheric_test2"

        selected = DEFAULT_CASES
        if args.cases:
            want = set(args.cases)
            selected = [(c, n) for c, n in DEFAULT_CASES if c in want]

        for cfg, np_ranks in selected:
            print(f"\n=== Running {cfg} (np={np_ranks}) ===", flush=True)
            proc = subprocess.run(
                [mpirun, "-np", str(np_ranks), str(binary), str(HERE / cfg)],
                cwd=ROOT,
            )
            if proc.returncode != 0:
                print(f"FAIL: {cfg} exited with code {proc.returncode}")
                return 1

    print("\n=== Evaluating gates and regenerating plots ===", flush=True)
    proc = subprocess.run([sys.executable, str(HERE / "plot_results.py")], cwd=ROOT)
    return proc.returncode


if __name__ == "__main__":
    raise SystemExit(main())
