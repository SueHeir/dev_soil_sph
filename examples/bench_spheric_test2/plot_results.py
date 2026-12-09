#!/usr/bin/env python3
"""Validate and plot SPHERIC Benchmark Test #2 (Kleefsman et al. 2005 / MARIN)
simulation time histories against the official MARIN experimental dataset.

Produces:
  - plots/spheric_test2_wave_heights.png   (H1-H4 free-surface heights vs MARIN)
  - plots/spheric_test2_pressures.png      (P1-P8 box impact pressures vs MARIN)
  - plots/spheric_test2_results.csv        (quantitative metrics and PASS/FAIL)

Exits non-zero if any required gate fails (including if the zero-g negative
control is not rejected by the same oracle).
"""

from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
DATA_DIR = HERE / "data"
PLOTS_DIR = HERE / "plots"

# Physical reference scales (Kleefsman et al. 2005 JCP 206:363-393)
RHO_0 = 1000.0
G = 9.81
H_0 = 0.550
P_HYDRO = RHO_0 * G * H_0  # 5395.5 Pa

# A priori validation pass bands (independent literature criteria; never back-fitted)
BAND_H_NRMSE_MAIN = 0.12     # H2, H3, H4 RMSE / H_0 <= 12%
BAND_H1_NRMSE = 0.15         # H1 (behind box wake) RMSE / H_0 <= 15%
BAND_ARRIVAL_DT = 0.10       # Wave/impact arrival time error <= 0.10 s
BAND_P1_PEAK_REL = 0.35      # P1 20 ms filtered first-impact peak within +/-35%
BAND_P_NRMSE = 0.25          # P1, P3 time-series RMSE / (rho g H_0) <= 25%
BAND_MASS_DRIFT = 1.0e-6     # Relative mass conservation drift
BAND_RHO_MAX_RATIO = 1.05    # Weak-compressibility max compression <= 5%

CASES = [
    ("coarse_dx050", "Coarse (dx = 50 mm)", "sim_coarse_dx050.csv", False, "#4c78a8", "--"),
    ("medium_dx037", "Medium (dx = 37 mm)", "sim_medium_dx037.csv", False, "#f58518", "-."),
    ("fine_dx028", "Fine (dx = 28 mm)", "sim_fine_dx028.csv", False, "#e45756", "-"),
    ("negctl_zerog", "NegCtl (g = 0)", "sim_negctl_zerog.csv", True, "#72b7b2", ":"),
]


def load_csv(path: Path) -> dict[str, np.ndarray]:
    with path.open(newline="", encoding="utf-8") as f:
        lines = [ln for ln in f if ln.strip() and not ln.lstrip().startswith("#")]
    reader = csv.DictReader(lines)
    cols: dict[str, list[float]] = {k: [] for k in (reader.fieldnames or [])}
    for row in reader:
        for k, v in row.items():
            cols[k].append(float(v))
    return {k: np.asarray(v, dtype=float) for k, v in cols.items()}


def moving_average(y: np.ndarray, window: int = 5) -> np.ndarray:
    """Centered boxcar filter (5 samples at 5 ms = 20 ms span)."""
    if window <= 1 or len(y) < window:
        return y.copy()
    kernel = np.ones(window, dtype=float) / float(window)
    return np.convolve(y, kernel, mode="same")


def arrival_time(t: np.ndarray, y: np.ndarray, threshold: float) -> float:
    idx = np.where(y > threshold)[0]
    if len(idx) == 0:
        return math.nan
    return float(t[idx[0]])


def evaluate_case(
    exp: dict[str, np.ndarray],
    sim: dict[str, np.ndarray],
    case_id: str,
    expect_reject: bool,
) -> dict[str, object]:
    t_sim = sim["t_s"]
    t_end = min(float(t_sim[-1]), 6.0)
    tu = np.arange(0.0, t_end + 1.0e-9, 0.005)

    metrics: dict[str, object] = {
        "case": case_id,
        "expect": "reject" if expect_reject else "accept",
        "t_end_s": t_end,
    }

    # Interpolate both experiment and simulation onto common 5 ms grid
    h_nrmse = {}
    for hk in ("H1_m", "H2_m", "H3_m", "H4_m"):
        e_val = np.interp(tu, exp["t_s"], exp[hk])
        s_val = np.interp(tu, t_sim, sim[hk])
        nrmse = float(np.sqrt(np.mean((s_val - e_val) ** 2)) / H_0)
        h_nrmse[hk] = nrmse
        metrics[f"{hk.split('_')[0]}_nrmse"] = nrmse

    h2_arr_exp = arrival_time(tu, np.interp(tu, exp["t_s"], exp["H2_m"]), 0.05)
    h2_arr_sim = arrival_time(tu, np.interp(tu, t_sim, sim["H2_m"]), 0.05)
    h3_arr_exp = arrival_time(tu, np.interp(tu, exp["t_s"], exp["H3_m"]), 0.05)
    h3_arr_sim = arrival_time(tu, np.interp(tu, t_sim, sim["H3_m"]), 0.05)
    metrics["H2_arr_s"] = h2_arr_sim
    metrics["H2_arr_err_s"] = abs(h2_arr_sim - h2_arr_exp) if not math.isnan(h2_arr_sim) else math.nan
    metrics["H3_arr_s"] = h3_arr_sim
    metrics["H3_arr_err_s"] = abs(h3_arr_sim - h3_arr_exp) if not math.isnan(h3_arr_sim) else math.nan

    # Pressure metrics on common 5 ms grid (raw and 20 ms filtered)
    m_imp = tu < 1.2
    p1_exp_raw = np.interp(tu, exp["t_s"], exp["P1_Pa"])
    p1_sim_raw = np.interp(tu, t_sim, sim["P1_Pa"])
    p1_exp_flt = moving_average(p1_exp_raw, 5)
    p1_sim_flt = moving_average(p1_sim_raw, 5)

    p3_exp_raw = np.interp(tu, exp["t_s"], exp["P3_Pa"])
    p3_sim_raw = np.interp(tu, t_sim, sim["P3_Pa"])
    p3_exp_flt = moving_average(p3_exp_raw, 5)
    p3_sim_flt = moving_average(p3_sim_raw, 5)

    p1_arr_exp = arrival_time(tu, p1_exp_raw, 500.0)
    p1_arr_sim = arrival_time(tu, p1_sim_raw, 500.0)
    p1_pk_exp = float(np.max(p1_exp_flt[m_imp]))
    p1_pk_sim = float(np.max(p1_sim_flt[m_imp]))
    p1_pk_sim_raw = float(np.max(p1_sim_raw[m_imp]))
    p3_pk_exp = float(np.max(p3_exp_flt[m_imp]))
    p3_pk_sim = float(np.max(p3_sim_flt[m_imp]))

    p1_nrmse = float(np.sqrt(np.mean((p1_sim_flt - p1_exp_flt) ** 2)) / P_HYDRO)
    p3_nrmse = float(np.sqrt(np.mean((p3_sim_flt - p3_exp_flt) ** 2)) / P_HYDRO)

    roof_max = max(
        float(np.max(moving_average(np.interp(tu, t_sim, sim[pk]), 5)))
        for pk in ("P5_Pa", "P6_Pa", "P7_Pa", "P8_Pa")
    )

    mass0 = float(sim["total_mass_kg"][0])
    mass_drift = float(np.max(np.abs(sim["total_mass_kg"] - mass0)) / max(mass0, 1.0e-12))
    rho_max_ratio = float(np.max(sim["rho_max"]) / RHO_0)
    finite_ok = bool(
        np.all(np.isfinite(sim["max_speed_ms"])) and np.all(np.isfinite(sim["rho_max"]))
    )

    metrics.update(
        {
            "P1_arr_s": p1_arr_sim,
            "P1_arr_err_s": abs(p1_arr_sim - p1_arr_exp) if not math.isnan(p1_arr_sim) else math.nan,
            "P1_peak_20ms_Pa": p1_pk_sim,
            "P1_peak_raw_Pa": p1_pk_sim_raw,
            "P1_peak_rel_err": abs(p1_pk_sim - p1_pk_exp) / p1_pk_exp,
            "P3_peak_20ms_Pa": p3_pk_sim,
            "P3_peak_rel_err": abs(p3_pk_sim - p3_pk_exp) / p3_pk_exp,
            "P1_nrmse": p1_nrmse,
            "P3_nrmse": p3_nrmse,
            "roof_peak_20ms_Pa": roof_max,
            "mass_rel_drift": mass_drift,
            "rho_max_ratio": rho_max_ratio,
        }
    )

    checks = {
        "H1_nrmse": h_nrmse["H1_m"] <= BAND_H1_NRMSE,
        "H2_nrmse": h_nrmse["H2_m"] <= BAND_H_NRMSE_MAIN,
        "H3_nrmse": h_nrmse["H3_m"] <= BAND_H_NRMSE_MAIN,
        "H4_nrmse": h_nrmse["H4_m"] <= BAND_H_NRMSE_MAIN,
        "H2_arr": not math.isnan(h2_arr_sim) and abs(h2_arr_sim - h2_arr_exp) <= BAND_ARRIVAL_DT,
        "H3_arr": not math.isnan(h3_arr_sim) and abs(h3_arr_sim - h3_arr_exp) <= BAND_ARRIVAL_DT,
        "P1_arr": not math.isnan(p1_arr_sim) and abs(p1_arr_sim - p1_arr_exp) <= BAND_ARRIVAL_DT,
        "P1_peak": abs(p1_pk_sim - p1_pk_exp) / p1_pk_exp <= BAND_P1_PEAK_REL,
        "P1_nrmse": p1_nrmse <= BAND_P_NRMSE,
        "P3_nrmse": p3_nrmse <= BAND_P_NRMSE,
        "roof_lt_front": roof_max < p1_pk_sim if p1_pk_sim > 0.0 else False,
        "mass": mass_drift <= BAND_MASS_DRIFT,
        "rho_bound": rho_max_ratio <= BAND_RHO_MAX_RATIO,
        "finite": finite_ok,
    }
    raw_pass = all(checks.values())
    failed_checks = [k for k, ok in checks.items() if not ok]
    if expect_reject:
        verdict = "PASS" if (not raw_pass and finite_ok) else "FAIL"
    else:
        verdict = "PASS" if raw_pass else "FAIL"

    metrics["verdict"] = verdict
    metrics["failed_checks"] = ";".join(failed_checks)
    return metrics


def plot_wave_heights(
    exp: dict[str, np.ndarray],
    loaded: list[tuple[str, str, bool, str, str, dict[str, np.ndarray]]],
) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 7.8), sharex=True, sharey=True)
    specs = [
        ("H4_m", "H4 (x = 2.638 m, reservoir)", axes[0, 0]),
        ("H3_m", "H3 (x = 1.488 m, downstream of gate)", axes[0, 1]),
        ("H2_m", "H2 (x = 0.992 m, front of box)", axes[1, 0]),
        ("H1_m", "H1 (x = 0.496 m, behind box)", axes[1, 1]),
    ]
    for col, title, ax in specs:
        ax.plot(
            exp["t_s"],
            exp[col],
            color="black",
            linewidth=1.5,
            label="MARIN exp. (Kleefsman 2005)",
            zorder=5,
        )
        for cid, label, is_neg, color, ls, sim in loaded:
            if is_neg and col not in ("H4_m", "H2_m"):
                continue
            ax.plot(
                sim["t_s"],
                sim[col],
                color=color,
                linestyle=ls,
                linewidth=1.3,
                alpha=0.9,
                label=label,
            )
        ax.set_title(title, fontsize=10.5)
        ax.set_xlim(0.0, 6.0)
        ax.set_ylim(-0.02, 0.62)
        ax.grid(True, alpha=0.25)
    axes[1, 0].set_xlabel("Time t [s]")
    axes[1, 1].set_xlabel("Time t [s]")
    axes[0, 0].set_ylabel("Water height H [m]")
    axes[1, 0].set_ylabel("Water height H [m]")
    axes[0, 0].legend(fontsize=8.5, loc="upper right")
    fig.suptitle(
        "SPHERIC Benchmark #2 (Kleefsman et al. 2005 / MARIN): Wave Gauges H1–H4",
        fontsize=12.5,
        fontweight="bold",
    )
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(PLOTS_DIR / "spheric_test2_wave_heights.png", dpi=160)
    plt.close(fig)


def plot_pressures(
    exp: dict[str, np.ndarray],
    loaded: list[tuple[str, str, bool, str, str, dict[str, np.ndarray]]],
) -> None:
    fig, axes = plt.subplots(2, 4, figsize=(15.5, 7.2), sharex=True)
    front_specs = [
        ("P1_Pa", "P1 (front, z=0.021 m)", 12.5),
        ("P2_Pa", "P2 (front, z=0.061 m)", 10.0),
        ("P3_Pa", "P3 (front, z=0.101 m)", 8.5),
        ("P4_Pa", "P4 (front, z=0.141 m)", 8.5),
    ]
    roof_specs = [
        ("P5_Pa", "P5 (roof, x=0.8035 m)", 4.0),
        ("P6_Pa", "P6 (roof, x=0.7635 m)", 4.0),
        ("P7_Pa", "P7 (roof, x=0.7235 m)", 4.0),
        ("P8_Pa", "P8 (roof, x=0.6835 m)", 4.0),
    ]

    tu = np.arange(0.0, 6.0001, 0.005)
    for row_idx, specs in enumerate((front_specs, roof_specs)):
        for col_idx, (col, title, ymax_kpa) in enumerate(specs):
            ax = axes[row_idx, col_idx]
            e_flt = moving_average(np.interp(tu, exp["t_s"], exp[col]), 5) / 1000.0
            ax.plot(tu, e_flt, color="black", linewidth=1.4, label="MARIN exp. (20 ms)", zorder=5)
            for cid, label, is_neg, color, ls, sim in loaded:
                if is_neg and col != "P1_Pa":
                    continue
                t_s = sim["t_s"]
                tu_c = np.arange(0.0, min(float(t_s[-1]), 6.0) + 1e-9, 0.005)
                s_flt = moving_average(np.interp(tu_c, t_s, sim[col]), 5) / 1000.0
                ax.plot(tu_c, s_flt, color=color, linestyle=ls, linewidth=1.2, alpha=0.9, label=label)
            ax.set_title(title, fontsize=9.5)
            ax.set_xlim(0.0, 6.0)
            ax.set_ylim(-0.3, ymax_kpa)
            ax.grid(True, alpha=0.25)
            if row_idx == 1:
                ax.set_xlabel("Time t [s]")
            if col_idx == 0:
                ax.set_ylabel("Pressure [kPa]")

    axes[0, 0].legend(fontsize=7.5, loc="upper right")
    fig.suptitle(
        "SPHERIC Benchmark #2 (Kleefsman et al. 2005 / MARIN): Impact Pressures P1–P8 (20 ms filtered)",
        fontsize=12.5,
        fontweight="bold",
    )
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(PLOTS_DIR / "spheric_test2_pressures.png", dpi=160)
    plt.close(fig)


def main() -> int:
    PLOTS_DIR.mkdir(parents=True, exist_ok=True)
    exp = load_csv(DATA_DIR / "marin_exp_data.csv")

    loaded = []
    results = []
    for cid, label, fname, is_neg, color, ls in CASES:
        p = DATA_DIR / fname
        if not p.is_file():
            print(f"SKIP: {fname} not present yet")
            continue
        sim = load_csv(p)
        loaded.append((cid, label, is_neg, color, ls, sim))
        res = evaluate_case(exp, sim, cid, is_neg)
        results.append(res)

    if not results:
        print("FAIL: no simulation CSVs found in data/")
        return 1

    # Write CSV summary
    fieldnames = list(results[0].keys())
    out_csv = PLOTS_DIR / "spheric_test2_results.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in results:
            w.writerow(r)

    plot_wave_heights(exp, loaded)
    plot_pressures(exp, loaded)

    print("\n=== SPHERIC Test #2 Validation Summary ===")
    for r in results:
        print(
            f"  {r['case']:14s} [{r['verdict']:4s}] "
            f"H1..H4 NRMSE=({r['H1_nrmse']:.3f},{r['H2_nrmse']:.3f},{r['H3_nrmse']:.3f},{r['H4_nrmse']:.3f}) "
            f"P1_arr={r['P1_arr_s']:.3f}s P1_pk20={r['P1_peak_20ms_Pa']:.0f}Pa "
            f"P1/P3_NRMSE=({r['P1_nrmse']:.3f},{r['P3_nrmse']:.3f}) "
            f"rho_max={r['rho_max_ratio']:.4f} fails=[{r['failed_checks']}]"
        )

    all_pass = all(r["verdict"] == "PASS" for r in results)
    return 0 if all_pass else 1


if __name__ == "__main__":
    raise SystemExit(main())
