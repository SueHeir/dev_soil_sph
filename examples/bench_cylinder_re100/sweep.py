#!/usr/bin/env python3
"""2-D Re=100 circular cylinder wake drag & Strouhal shedding validation driver.

Builds `bench_cylinder_re100` with `--features mpi_backend` (falls back to serial
if `mpirun` is absent), runs `config.toml`, cross-checks C_D and St against
Tafuni et al. (2018), Marrone et al. (2013), and Williamson (1989), and
regenerates `plots/cylinder_re100_validation.png`.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT_DIR = HERE / "out"
PLOTS_DIR = HERE / "plots"

# A priori literature pass bands (Tafuni 2018, Marrone 2013, Williamson 1989).
CD_BAND = (1.20, 1.65)
ST_BAND = (0.145, 0.185)
CL_RMS_MIN = 0.05


def parse_metrics(stdout: str) -> dict[str, float]:
    keys = [
        "n_ranks",
        "natoms_final",
        "total_spawned",
        "total_removed",
        "cd_mean",
        "cl_rms",
        "cl_max",
        "strouhal",
        "shedding_cycles",
        "wall_secs",
    ]
    out: dict[str, float] = {}
    for k in keys:
        m = re.search(rf"{k}:\s*([0-9eE.+\-]+)", stdout)
        if not m:
            raise RuntimeError(f"failed to parse {k} from output:\n{stdout}")
        out[k] = float(m.group(1))
    return out


CASES = {
    # label: (config, out_dir, ranks)
    # d16: original 10 D-periodic case (first submission; recorded FAIL, raw estimator).
    "d16": ("config.toml", "out", 4),
    # d24: 10 D, D/dx = 24 (~4.5 h on a Mac; WITHHELD).
    "d24": ("config_d24.toml", "out_d24", 8),
    # Resubmission cases, declared 2026-12-09 BEFORE either was run:
    "h20": ("config_h20.toml", "out_h20", 8),          # GATE case: D/dx = 16, 20 D height
    "d12h20": ("config_d12_h20.toml", "out_d12_h20", 8),  # 2nd resolution point, D/dx = 12
    # Added 08:45 UTC, after h20/d12h20 launched but before any of their output was read:
    "d24h20": ("config_d24_h20.toml", "out_d24_h20", 12),  # 3rd resolution point, reported only
    # Added 2026-12-09 15:17 UTC, before any h20 force output was read: the original
    # h20 launch's output was lost (no out_h20 on either Mac), so h20 was relaunched on
    # mini-1 at 14:52 UTC; both Macs then went to load ~50-60 and it slowed to ~3 steps/s.
    # An identical copy (only out_dir differs) was launched on elizabeth-hpc (x86_64 Linux).
    "h20hpc": ("config_h20.toml", "out_h20_hpc", 8),
}
# Gate-selection rule, fixed at the same time and independent of the results:
# the gate is h20 (mini-1) if it reached t U/D >= 71.9 within its cap; otherwise
# h20hpc if it did; otherwise the gate run is incomplete and the verdict is FAIL
# (incomplete), scored on whatever window exists.
GATE_CANDIDATES = ("h20", "h20hpc")
T_COMPLETE = 71.9

# ---------------------------------------------------------------------------
# Force-measure protocol for the resubmission, FIXED BEFORE the h20 / d12h20
# runs (committed ahead of them; see README "Resubmission protocol").
#   * C_D  = arithmetic mean of the raw boundary-particle drag over t >= 35
#            (a linear filter does not change a mean, so no filtering here).
#   * C_L  is low-passed with a zero-phase 4th-order Butterworth filter
#            (scipy.signal.butter + filtfilt) at cutoff St_c = 0.5 before the
#            Strouhal and rms estimators are applied. St_c is ~3x the shedding
#            band [0.145, 0.185] and ~6x below the WCSPH acoustic noise the
#            first run showed at St ~ 3-5, so it cannot select the answer.
#   * St   = upward mean crossings of the filtered C_L (same estimator as
#            before); the FFT peak of the filtered C_L must agree within 10 %.
#   * Shedding: filtered C_L rms >= 0.05 and >= 3 cycles.
#   * Bands are the original a priori bands, unchanged.
# The gate verdict is the h20 case. d12h20 is scored against the same bands
# and reported, and the C_D change d12 -> d16 is reported as the resolution
# trend; it is not part of the pass/fail.
# ---------------------------------------------------------------------------
LOWPASS_ST = 0.5
LOWPASS_ORDER = 4
FILTERED_CASES = {"h20", "h20hpc", "d12h20", "d24h20"}
GATE_CASE = "h20"


def lowpass(sig: np.ndarray, dt_s: float) -> np.ndarray:
    from scipy.signal import butter, filtfilt
    b, a = butter(LOWPASS_ORDER, LOWPASS_ST, btype="low", fs=1.0 / dt_s)
    return filtfilt(b, a, sig)


def analyze_history(path: Path, t_avg_start: float, filtered: bool = False) -> dict[str, float]:
    """Recompute C_D / C_L / St from force_history.csv with the same
    mean-crossing algorithm the Rust driver uses, plus an FFT cross-check."""
    ts, cds, cls = [], [], []
    with path.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            ts.append(float(row["t"]))
            cds.append(float(row["cd"]))
            cls.append(float(row["cl"]))
    ts_a, cds_a, cls_a = np.array(ts), np.array(cds), np.array(cls)
    cls_raw = cls_a.copy()
    if filtered:
        cls_a = lowpass(cls_a, float(np.median(np.diff(ts_a))))
    mask = ts_a >= t_avg_start
    t_win, cd_win, cl_win = ts_a[mask], cds_a[mask], cls_a[mask]
    cl0 = cl_win - np.mean(cl_win)
    up = np.where((cl0[:-1] <= 0.0) & (cl0[1:] > 0.0))[0]
    cross = t_win[up] + (-cl0[up] / (cl0[up + 1] - cl0[up])) * (t_win[up + 1] - t_win[up])
    st = (len(cross) - 1) / (cross[-1] - cross[0]) if len(cross) >= 2 else 0.0
    dt_s = float(np.median(np.diff(t_win)))
    freqs = np.fft.rfftfreq(len(cl0), d=dt_s)
    amp = np.abs(np.fft.rfft(cl0)) * 2.0 / len(cl0)
    st_fft = float(freqs[int(np.argmax(amp[1:]) + 1)])
    # DIAGNOSTIC ONLY (not used for the verdict, which keeps the a priori
    # mean-crossing estimator): strongest C_L FFT peak restricted to the
    # physically plausible shedding band 0.05 < St < 0.5, and its amplitude.
    sel = (freqs > 0.05) & (freqs < 0.5)
    i_b = int(np.argmax(np.where(sel, amp, 0.0)))
    st_fft_band, amp_fft_band = float(freqs[i_b]), float(amp[i_b])
    # Peak-to-peak / 2 lift amplitude, comparable to Tafuni (2018) Table 2.
    cl_amp = 0.5 * (float(np.max(cl_win)) - float(np.min(cl_win)))
    return {
        "ts": ts_a, "cds": cds_a, "cls": cls_a, "cls_raw": cls_raw, "filtered": filtered,
        "cl_rms_raw": float(np.std(cls_raw[mask])),
        "cd_mean": float(np.mean(cd_win)), "cd_std": float(np.std(cd_win)),
        "cl_rms": float(np.std(cl_win)), "cl_amp": cl_amp,
        "strouhal": float(st), "st_fft": st_fft,
        "st_fft_band": st_fft_band, "amp_fft_band": amp_fft_band, "df_fft": float(freqs[1]),
        "shedding_cycles": float(max(len(cross) - 1, 0)),
        "t_end": float(ts_a[-1]),
    }


def run_case(label: str) -> int:
    cfg_name, _, ranks = CASES[label]
    cfg = HERE / cfg_name
    mpirun = shutil.which("mpirun") or shutil.which("mpiexec")
    feats = ["--features", "mpi_backend"] if mpirun else []
    subprocess.run(["cargo", "build", "--release", *feats, "--example", "bench_cylinder_re100"],
                   cwd=ROOT, check=True)
    binary = ROOT / "target" / "release" / "examples" / "bench_cylinder_re100"
    if mpirun:
        cmd = [mpirun, "-np", str(ranks), str(binary), str(cfg)]
    else:
        cfg_serial = HERE / f"{cfg.stem}_serial.toml"
        cfg_serial.write_text(re.sub(r"processors_x\s*=\s*\d+", "processors_x = 1",
                                     cfg.read_text(encoding="utf-8")), encoding="utf-8")
        cmd = [str(binary), str(cfg_serial)]
    print(f"=== running: {' '.join(cmd)} ===", flush=True)
    return subprocess.run(cmd, cwd=ROOT).returncode


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cases", default="h20,d12h20,d24h20", help="comma list of " + ",".join(CASES))
    ap.add_argument("--analyze-only", action="store_true",
                    help="skip the simulations; analyze existing out*/force_history.csv")
    ap.add_argument("--host", default="", help="host label recorded in the results CSV")
    args = ap.parse_args()
    labels = [c for c in args.cases.split(",") if c]

    if not args.analyze_only:
        for lab in labels:
            rc = run_case(lab)
            print(f"{lab}: driver exit {rc}")

    t_avg_start = 35.0
    res: dict[str, dict] = {}
    for lab in labels:
        hist = HERE / CASES[lab][1] / "force_history.csv"
        if not hist.exists():
            print(f"{lab}: WITHHELD (no {hist.relative_to(ROOT)})")
            continue
        res[lab] = analyze_history(hist, t_avg_start, filtered=lab in FILTERED_CASES)
    done = [c for c in GATE_CANDIDATES if c in res and res[c]["t_end"] >= T_COMPLETE]
    present = [c for c in GATE_CANDIDATES if c in res]
    incomplete = not done
    primary = done[0] if done else (present[0] if present else "d16")
    if primary not in res:
        print("FAIL: no gate-case output")
        return 1

    PLOTS_DIR.mkdir(parents=True, exist_ok=True)
    rows = []
    all_ok = True
    for lab, r in res.items():
        ok = (CD_BAND[0] <= r["cd_mean"] <= CD_BAND[1]
              and ST_BAND[0] <= r["strouhal"] <= ST_BAND[1]
              and r["cl_rms"] >= CL_RMS_MIN and r["shedding_cycles"] >= 3)
        if r["filtered"]:
            ok = ok and abs(r["st_fft"] - r["strouhal"]) <= 0.10 * r["strouhal"]
        if lab == primary:
            if lab in GATE_CANDIDATES and incomplete:
                ok = False  # gate run did not reach t U/D = 72
            all_ok = ok
        print(f"{lab}: C_D={r['cd_mean']:.4f} (std {r['cd_std']:.4f})  St={r['strouhal']:.4f} "
              f"(FFT {r['st_fft']:.4f}; diag. band peak {r['st_fft_band']:.4f} amp {r['amp_fft_band']:.4f})  C_L rms={r['cl_rms']:.4f} amp={r['cl_amp']:.4f} "
              f"raw C_L rms={r['cl_rms_raw']:.4f} filtered={r['filtered']} "
              f"cycles={int(r['shedding_cycles'])}  t_end={r['t_end']:.1f}  -> {'PASS' if ok else 'FAIL'}"
              f"{'  [GATE]' if lab == primary else '  [reported]'}")
        rows.append([lab, "lowpass" if r["filtered"] else "raw", f"{r['t_end']:.3f}", f"{r['cd_mean']:.5f}", f"{r['cd_std']:.5f}",
                     f"{r['strouhal']:.5f}", f"{r['st_fft']:.5f}", f"{r['st_fft_band']:.5f}", f"{r['amp_fft_band']:.5f}", f"{r['cl_rms']:.5f}",
                     f"{r['cl_amp']:.5f}", str(int(r["shedding_cycles"])), "PASS" if ok else "FAIL"])
    with (PLOTS_DIR / "cylinder_re100_results.csv").open("w", newline="", encoding="utf-8") as fh:
        fh.write(f"# host={args.host or 'unrecorded'}; window t >= {t_avg_start}\n")
        w = csv.writer(fh)
        w.writerow(["case", "cl_estimator", "t_end", "cd_mean", "cd_std", "strouhal", "st_fft", "st_fft_band_diag", "amp_fft_band_diag", "cl_rms",
                    "cl_amp", "shedding_cycles", "verdict"])
        fh.write(f"# gate case = {primary}\n")
        w.writerows(rows)

    if "d12h20" in res and "h20" in res:
        dcd = res["h20"]["cd_mean"] - res["d12h20"]["cd_mean"]
        print(f"resolution trend: C_D(D/dx=16) - C_D(D/dx=12) = {dcd:+.4f}; "
              f"St change {res['h20']['strouhal'] - res['d12h20']['strouhal']:+.4f}")
    m = res[primary]
    ts_a, cds_a, cls_a, st_fft = m["ts"], m["cds"], m["cls"], m["st_fft"]
    OUT_DIR_PLOT = HERE / CASES[primary][1]

    # Load wake snapshot across all rank CSVs.
    xs, zs, vxs, vzs = [], [], [], []
    for snap in sorted(OUT_DIR_PLOT.glob("wake_snapshot_r*.csv")):
        with snap.open(newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                if float(row["is_boundary"]) < 0.5:
                    xs.append(float(row["x"]))
                    zs.append(float(row["z"]))
                    vxs.append(float(row["vx"]))
                    vzs.append(float(row["vz"]))
    xs_a = np.array(xs)
    zs_a = np.array(zs)
    spd_a = np.hypot(np.array(vxs), np.array(vzs))

    # Plot 3-panel validation figure.
    PLOTS_DIR.mkdir(parents=True, exist_ok=True)
    fig = plt.figure(figsize=(11.5, 7.2), dpi=150)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.15])

    ax1 = fig.add_subplot(gs[0, 0])
    ax1.plot(ts_a, cds_a, color="#1f77b4", lw=1.2, label=f"$C_D(t)$ (mean={m['cd_mean']:.3f})")
    for lab2, col in (("d24", "#8c564b"), ("d12h20", "#8c564b"), ("d24h20", "#e377c2")):
        if lab2 in res and lab2 != primary:
            ax1.plot(res[lab2]["ts"], res[lab2]["cds"], color=col, lw=0.8, alpha=0.6,
                     label=f"{lab2} (mean={res[lab2]['cd_mean']:.3f})")
    ax1.axhspan(CD_BAND[0], CD_BAND[1], color="#2ca02c", alpha=0.14, label="Ref band [1.20, 1.65]")
    ax1.axhline(1.35, color="#d62728", ls="--", lw=1.0, label="Liu et al. (1998) 1.35")
    ax1.axhline(1.33, color="#ff7f0e", ls=":", lw=1.1, label="Calhoun (2002) 1.33")
    ax1.axvline(35.0, color="gray", ls="-.", lw=0.8)
    ax1.set_xlabel("Time $t U_\\infty / D$")
    ax1.set_ylabel("Drag coefficient $C_D$")
    ax1.set_title("2-D Re=100 Cylinder Drag Coefficient")
    ax1.set_ylim(0.5, 2.2)
    ax1.grid(True, alpha=0.3)
    ax1.legend(fontsize=7.5, loc="upper right")

    ax2 = fig.add_subplot(gs[0, 1])
    if m["filtered"]:
        ax2.plot(ts_a, m["cls_raw"], color="#c5b0d5", lw=0.5, label="raw $C_L$")
    ax2.plot(ts_a, cls_a, color="#9467bd", lw=1.1,
             label=f"$C_L(t)${' low-pass St<0.5' if m['filtered'] else ''} (RMS={m['cl_rms']:.3f})")
    ax2.axvline(35.0, color="gray", ls="-.", lw=0.8)
    ax2.set_xlabel("Time $t U_\\infty / D$")
    ax2.set_ylabel("Lift coefficient $C_L$")
    ax2.set_title(f"Lift: mean-crossing St = {m['strouhal']:.3f}, FFT peak = {st_fft:.3f}, "
                  f"0.05-0.5 band peak = {m['st_fft_band']:.3f} (diag.)", fontsize=9)
    ax2.grid(True, alpha=0.3)
    ax2.legend(fontsize=8.0, loc="upper left")

    ax3 = fig.add_subplot(gs[1, :])
    sc = ax3.scatter(xs_a, zs_a, c=spd_a, s=2.2, cmap="viridis", vmin=0.0, vmax=1.35, rasterized=True)
    cyl = plt.Circle((0.0, 0.0), 0.5, facecolor="white", edgecolor="black", lw=1.2, zorder=5)
    ax3.add_patch(cyl)
    ax3.axvline(-3.5, color="cyan", ls="--", lw=0.9, label="Inlet/Outlet planes")
    ax3.axvline(11.5, color="cyan", ls="--", lw=0.9)
    ax3.set_aspect("equal")
    ax3.set_xlim(-3.8, 11.8)
    ax3.set_ylim(-3.5, 3.5)  # zoom on the wake
    ax3.set_xlabel("$x / D$")
    ax3.set_ylabel("$z / D$")
    ax3.set_title("Instantaneous Speed $|\\mathbf{u}| / U_\\infty$ Showing von Kármán Vortex Street")
    cbar = fig.colorbar(sc, ax=ax3, fraction=0.025, pad=0.015)
    cbar.set_label("$|\\mathbf{u}| / U_\\infty$")

    fig.tight_layout()
    plot_path = PLOTS_DIR / "cylinder_re100_validation.png"
    fig.savefig(plot_path)
    plt.close(fig)
    print(f"Wrote {plot_path}")

    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
