#!/usr/bin/env python3
"""Run the Lube et al. (2005) PRE 72:041301 granular column collapse sweep.

Builds and executes `bench_lube2005_granular_collapse` across all aspect ratios
(a = 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0) plus the over-frictional a=2 negative
control, then the a = 0.5 matched vertical-resolution ladder (dx = 3 mm / 8
layers and dx = 2 mm / 12 layers alongside the dx = 4 mm / 6-layer baseline),
regenerates the plots and CSV summaries, and exits non-zero if any gate fails.
"""

from __future__ import annotations

import csv
import importlib.util
import subprocess
import sys
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CASES = [
    "config_a0p5.toml",
    "config_a1.toml",
    "config_a1p5.toml",
    "config_a2.toml",
    "config_a3.toml",
    "config_a5.toml",
    "config_a7.toml",
    "config_negctl.toml",
]
# a = 0.5 vertical-resolution ladder (config_a0p5.toml is the dx = 4 mm rung).
RESOLUTION_CASES = [
    "config_a0p5_dx3.toml",
    "config_a0p5_dx2.toml",
]


# plot_results.py computes the toe/area/resolution gates with numpy and draws
# them with matplotlib; without both those gates cannot be evaluated.
POST_DEPS = ("numpy", "matplotlib")


def missing_post_deps() -> list[str]:
    return [m for m in POST_DEPS if importlib.util.find_spec(m) is None]


def run_case(binary: Path, config: str) -> bool:
    print(f"=== {config} ===", flush=True)
    completed = subprocess.run([str(binary), str(HERE / config)], cwd=ROOT)
    passed = completed.returncode == 0
    if not passed:
        print(f"FAIL: {config} exit={completed.returncode}; expected 0")
    return passed


def verify_plot_summary() -> bool:
    summary = HERE / "plots" / "lube2005_results.csv"
    with summary.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != len(CASES):
        raise RuntimeError(f"expected {len(CASES)} results, found {len(rows)}")
    for img in ("lube2005_scaling.png", "lube2005_profiles.png"):
        if not (HERE / "plots" / img).is_file():
            raise RuntimeError(f"expected plot {img} was not generated")
    failed = [row["case"] for row in rows if row["run_result"] != "PASS"]
    res_summary = HERE / "plots" / "lube2005_a0p5_resolution.csv"
    with res_summary.open(newline="", encoding="utf-8") as handle:
        res_rows = [r for r in csv.DictReader(handle) if r["run_result"] != "DIAG"]
    if len(res_rows) != len(RESOLUTION_CASES) + 1:
        raise RuntimeError(f"expected {len(RESOLUTION_CASES) + 1} resolution rows, found {len(res_rows)}")
    if not (HERE / "plots" / "lube2005_a0p5_resolution.png").is_file():
        raise RuntimeError("expected plot lube2005_a0p5_resolution.png was not generated")
    failed += [f"a=0.5 {r['case']}" for r in res_rows if r["run_result"] != "PASS"]
    if failed:
        print("FAIL: Lube 2005 reference misses in " + ", ".join(failed))
        return False
    return True


def main() -> int:
    try:
        subprocess.run(
            ["cargo", "build", "--release", "--example", "bench_lube2005_granular_collapse"],
            cwd=ROOT,
            check=True,
        )
        binary = ROOT / "target" / "release" / "examples" / "bench_lube2005_granular_collapse"
        case_ok = [run_case(binary, config) for config in CASES + RESOLUTION_CASES]
        missing = missing_post_deps()
        if missing:
            print(
                f"WITHHELD: post-processing gates and plots need {', '.join(missing)}, "
                f"not installed for {sys.executable}. Per-case executable gates: "
                f"{sum(case_ok)}/{len(case_ok)} exited 0. Re-run plot_results.py "
                "with numpy+matplotlib to evaluate the remaining gates."
            )
            return 1
        subprocess.run([sys.executable, str(HERE / "plot_results.py")], cwd=ROOT, check=True)
        plot_ok = verify_plot_summary()
    except (OSError, RuntimeError, subprocess.CalledProcessError) as error:
        print(f"CHECKS FAILED: {error}")
        return 1
    if all(case_ok) and plot_ok:
        print("ALL CHECKS PASSED: Lube et al. (2005) PRE 72:041301 benchmark sweep")
        return 0
    print("CHECKS FAILED: one or more Lube 2005 cases outside cited bands")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
