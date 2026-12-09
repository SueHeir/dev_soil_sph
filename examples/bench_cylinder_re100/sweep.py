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
    "d16": ("config.toml", "out", 4),
    "d24": ("config_d24.toml", "out_d24", 8),
}


def analyze_history(path: Path, t_avg_start: float) -> dict[str, float]:
    """Recompute C_D / C_L / St from force_history.csv with the same
    mean-crossing algorithm the Rust driver uses, plus an FFT cross-check."""
    ts, cds, cls = [], [], []
    with path.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            ts.append(float(row["t"]))
            cds.append(float(row["cd"]))
            cls.append(float(row["cl"]))
    ts_a, cds_a, cls_a = np.array(ts), np.array(cds), np.array(cls)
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
        "ts": ts_a, "cds": cds_a, "cls": cls_a,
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
    ap.add_argument("--cases", default="d16,d24", help="comma list of " + ",".join(CASES))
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
        res[lab] = analyze_history(hist, t_avg_start)
    if "d16" not in res:
        print("FAIL: primary d16 case has no output")
        return 1

    PLOTS_DIR.mkdir(parents=True, exist_ok=True)
    rows = []
    all_ok = True
    for lab, r in res.items():
        ok = (CD_BAND[0] <= r["cd_mean"] <= CD_BAND[1]
              and ST_BAND[0] <= r["strouhal"] <= ST_BAND[1]
              and r["cl_rms"] >= CL_RMS_MIN and r["shedding_cycles"] >= 3)
        all_ok &= ok
        print(f"{lab}: C_D={r['cd_mean']:.4f} (std {r['cd_std']:.4f})  St={r['strouhal']:.4f} "
              f"(FFT {r['st_fft']:.4f}; diag. band peak {r['st_fft_band']:.4f} amp {r['amp_fft_band']:.4f})  C_L rms={r['cl_rms']:.4f} amp={r['cl_amp']:.4f} "
              f"cycles={int(r['shedding_cycles'])}  t_end={r['t_end']:.1f}  -> {'PASS' if ok else 'FAIL'}")
        rows.append([lab, f"{r['t_end']:.3f}", f"{r['cd_mean']:.5f}", f"{r['cd_std']:.5f}",
                     f"{r['strouhal']:.5f}", f"{r['st_fft']:.5f}", f"{r['st_fft_band']:.5f}", f"{r['amp_fft_band']:.5f}", f"{r['cl_rms']:.5f}",
                     f"{r['cl_amp']:.5f}", str(int(r["shedding_cycles"])), "PASS" if ok else "FAIL"])
    with (PLOTS_DIR / "cylinder_re100_results.csv").open("w", newline="", encoding="utf-8") as fh:
        fh.write(f"# host={args.host or 'unrecorded'}; window t >= {t_avg_start}\n")
        w = csv.writer(fh)
        w.writerow(["case", "t_end", "cd_mean", "cd_std", "strouhal", "st_fft", "st_fft_band_diag", "amp_fft_band_diag", "cl_rms",
                    "cl_amp", "shedding_cycles", "verdict"])
        w.writerows(rows)

    m = res["d16"]
    ts_a, cds_a, cls_a, st_fft = m["ts"], m["cds"], m["cls"], m["st_fft"]
    OUT_DIR_PLOT = HERE / CASES["d16"][1]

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
    if "d24" in res:
        ax1.plot(res["d24"]["ts"], res["d24"]["cds"], color="#8c564b", lw=0.9, alpha=0.8,
                 label=f"$D/\\Delta x$=24 (mean={res['d24']['cd_mean']:.3f})")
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
    ax2.plot(ts_a, cls_a, color="#9467bd", lw=1.1, label=f"$C_L(t)$ (RMS={m['cl_rms']:.3f})")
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
    ax3.set_ylim(-3.5, 3.5)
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
