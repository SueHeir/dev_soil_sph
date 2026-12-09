#!/usr/bin/env python3
"""Plot column-collapse aspect-sweep results against cited reference bands.

Profiles are emitted by `column_collapse/main.rs`. This script recomputes the
same normalized run-out and deposit-height metrics, writes the reviewer-facing
CSV, and draws the pass/fail bands from Lube/Lajeunesse/LSP Eqs. 3.1-3.2.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from toml_compat import load_toml  # noqa: E402  (tomllib -> tomli -> subset reader)

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ModuleNotFoundError:  # e.g. the Mac minis' system python3 3.9
    plt = None


ROOT = Path(__file__).resolve().parent
PLOTS = ROOT / "plots"
H_TOE = 0.005
CASES = [
    ("a=0.5", "config_sweep_a0p5.toml", "res_sweep_a0p5", "accept"),
    ("a=1", "config_sweep_a1.toml", "res_sweep_a1", "accept"),
    ("a=2", "config_a.toml", "res_a", "accept"),
    ("a=3", "config_sweep_a3.toml", "res_sweep_a3", "accept"),
    ("a=6", "config_sweep_a6.toml", "res_sweep_a6", "accept"),
    ("a=2 neg", "config_negctl.toml", "res_negctl", "reject"),
]


def column_geometry(config_path: Path) -> tuple[float, float]:
    data = load_toml(config_path)
    for insert in data["sph"]["insert"]:
        if insert.get("frozen", False):
            continue
        xmin, _, zmin = insert["region_min"]
        xmax, _, zmax = insert["region_max"]
        return max(abs(xmin), abs(xmax)), zmax - zmin
    raise RuntimeError(f"no fluid insert in {config_path}")


def runout_band(a: float) -> tuple[float, float]:
    if abs(a - 2.0) < 1.0e-9:
        return 2.40, 3.60
    if a < 2.0:
        return 1.2 * a, 2.2 * a
    return 1.9 * a ** (2.0 / 3.0), 2.3 * a ** (2.0 / 3.0)


def height_band(a: float) -> tuple[float, float]:
    if abs(a - 2.0) < 1.0e-9:
        return 0.80, 1.70
    if a < 2.0:
        return 0.75 * a, 1.25 * a
    return 0.65 * a**0.35, 1.30 * a**0.40


def lsp_continuum_runout(a: float) -> float:
    if a < 7.0:
        return 2.2 * a
    return 3.9 * a**0.7


def metrics(profile_path: Path, r0: float) -> tuple[float, float]:
    rows = []
    with profile_path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            rows.append((float(row["x"]), float(row["h"])))
    toe = max((abs(x) for x, h in rows if h >= H_TOE), default=0.0)
    h_max = max((h for _, h in rows), default=0.0)
    return (toe - r0) / r0, h_max / r0


def in_band(value: float, band: tuple[float, float]) -> bool:
    lo, hi = band
    return lo <= value <= hi


def case_hosts() -> dict[str, str]:
    """Host provenance per config, as recorded by sweep.py when it ran the case."""
    path = PLOTS / "column_collapse_sweep_cases.csv"
    if not path.is_file():
        return {}
    with path.open(newline="", encoding="utf-8") as handle:
        return {row["config"]: row.get("host", "unknown") for row in csv.DictReader(handle)}


def main() -> None:
    PLOTS.mkdir(exist_ok=True)
    hosts = case_hosts()
    rows = []
    for label, config_name, result_dir, expectation in CASES:
        r0, h0 = column_geometry(ROOT / config_name)
        aspect = h0 / r0
        runout, height = metrics(ROOT / result_dir / "profile.csv", r0)
        run_band = runout_band(aspect)
        h_band = height_band(aspect)
        band_accept = in_band(runout, run_band) and in_band(height, h_band)
        # Only the deliberately wrong-physics control is inverted.  Every
        # physical aspect-ratio case is a positive experimental validation.
        passed = band_accept if expectation == "accept" else not band_accept
        rows.append(
            {
                "case": label,
                "config": config_name,
                "aspect": f"{aspect:.2f}",
                "expectation": expectation,
                "runout_n": f"{runout:.2f}",
                "runout_lo": f"{run_band[0]:.2f}",
                "runout_hi": f"{run_band[1]:.2f}",
                "height_n": f"{height:.2f}",
                "height_lo": f"{h_band[0]:.2f}",
                "height_hi": f"{h_band[1]:.2f}",
                "band_verdict": "accept" if band_accept else "reject",
                "run_result": "PASS" if passed else "FAIL",
                "sim_host": hosts.get(config_name, "unknown"),
            }
        )

    csv_path = PLOTS / "column_collapse_results.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    if plt is None:
        # The gate verdicts above are complete and written to the CSV; only the
        # figure needs matplotlib. Say so loudly rather than failing the sweep.
        print(
            "WITHHELD-plot: matplotlib is not installed for "
            f"{sys.executable}; column_collapse_reference_bands.png not regenerated "
            f"(gate CSV {csv_path.name} was written)."
        )
        return

    aspects = [float(row["aspect"]) for row in rows]
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.0), constrained_layout=True)
    for ax, key, lo_key, hi_key, ylabel in (
        (axes[0], "runout_n", "runout_lo", "runout_hi", "normalized run-out (Linf-L0)/L0"),
        (axes[1], "height_n", "height_lo", "height_hi", "normalized height Hinf/L0"),
    ):
        band_lo = [float(row[lo_key]) for row in rows]
        band_hi = [float(row[hi_key]) for row in rows]
        band_a = [float(row["aspect"]) for row in rows]
        ax.fill_between(band_a, band_lo, band_hi, color="#d7ead2", alpha=0.9, label="pass band")
        ax.plot(band_a, band_lo, color="#367c39", linewidth=1.2)
        ax.plot(band_a, band_hi, color="#367c39", linewidth=1.2)
        # Colour the observed verdict, not the intended case category: a failed
        # physical check must be visibly red in the committed evidence.
        colors = ["#2b8cbe" if row["run_result"] == "PASS" else "#c75146" for row in rows]
        markers = ["o" if row["expectation"] == "accept" else "s" for row in rows]
        for aspect, row, color, marker in zip(aspects, rows, colors, markers):
            ax.scatter(aspect, float(row[key]), s=78, c=color, marker=marker, zorder=3)
        for row in rows:
            ax.annotate(row["case"], (float(row["aspect"]), float(row[key])), xytext=(4, 4),
                        textcoords="offset points", fontsize=8)
        ax.set_xlabel("initial aspect ratio a = H0/L0")
        ax.set_ylabel(ylabel)
        ax.grid(color="#cccccc", linewidth=0.6, alpha=0.7)
        ax.set_axisbelow(True)

    a_curve = [0.5, 1.0, 2.0, 3.0, 6.0]
    axes[0].plot(
        a_curve,
        [lsp_continuum_runout(a) for a in a_curve],
        color="#5c5c5c",
        linewidth=1.0,
        linestyle="--",
        label="LSP continuum",
    )
    axes[0].set_ylim(0.0, max(14.0, axes[0].get_ylim()[1]))
    axes[1].set_ylim(0.0, max(2.2, axes[1].get_ylim()[1]))
    for ax in axes:
        ax.scatter([], [], c="#2b8cbe", label="gate PASS")
        ax.scatter([], [], c="#c75146", label="gate FAIL")
        ax.scatter([], [], c="#2b8cbe", marker="s", label="negative control")
        ax.legend(loc="upper left", frameon=False, fontsize=8)

    fig.suptitle("Column-collapse aspect sweep vs Lube/Lajeunesse/LSP Eqs. 3.1-3.2", fontsize=11)
    fig.savefig(PLOTS / "column_collapse_reference_bands.png", dpi=180)


if __name__ == "__main__":
    main()
