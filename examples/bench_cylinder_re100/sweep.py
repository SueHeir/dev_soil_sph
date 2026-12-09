#!/usr/bin/env python3
"""2-D Re=100 circular cylinder wake drag & Strouhal shedding validation driver.

Builds `bench_cylinder_re100` with `--features mpi_backend` (falls back to serial
if `mpirun` is absent), runs `config.toml`, cross-checks C_D and St against
Tafuni et al. (2018), Marrone et al. (2013), and Williamson (1989), and
regenerates `plots/cylinder_re100_validation.png`.
"""

from __future__ import annotations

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


def main() -> int:
    mpirun = shutil.which("mpirun") or shutil.which("mpiexec")
    cfg = HERE / "config.toml"

    if mpirun:
        print("=== building bench_cylinder_re100 (--release --features mpi_backend) ===", flush=True)
        subprocess.run(
            [
                "cargo",
                "build",
                "--release",
                "--features",
                "mpi_backend",
                "--example",
                "bench_cylinder_re100",
            ],
            cwd=ROOT,
            check=True,
        )
        binary = ROOT / "target" / "release" / "examples" / "bench_cylinder_re100"
        cmd = [mpirun, "-np", "4", str(binary), str(cfg)]
    else:
        print("=== building bench_cylinder_re100 (--release, serial) ===", flush=True)
        subprocess.run(
            ["cargo", "build", "--release", "--example", "bench_cylinder_re100"],
            cwd=ROOT,
            check=True,
        )
        binary = ROOT / "target" / "release" / "examples" / "bench_cylinder_re100"
        # Serial override: patch processors_x = 1 in a temp copy.
        cfg_serial = HERE / "config_serial.toml"
        cfg_serial.write_text(
            re.sub(r"processors_x\s*=\s*\d+", "processors_x = 1", cfg.read_text(encoding="utf-8")),
            encoding="utf-8",
        )
        cmd = [str(binary), str(cfg_serial)]

    # Clear stale rank snapshots before run.
    if OUT_DIR.exists():
        for p in OUT_DIR.glob("wake_snapshot_r*.csv"):
            p.unlink()

    print(f"=== running: {' '.join(cmd)} ===", flush=True)
    proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    print(proc.stdout.strip())
    if proc.stderr.strip():
        print(proc.stderr.strip(), file=sys.stderr)

    if proc.returncode != 0:
        print(f"FAIL: bench_cylinder_re100 exited with {proc.returncode}")
        return 1

    m = parse_metrics(proc.stdout)

    # Load force history and compute FFT cross-check on Strouhal frequency.
    ts, cds, cls = [], [], []
    with (OUT_DIR / "force_history.csv").open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            ts.append(float(row["t"]))
            cds.append(float(row["cd"]))
            cls.append(float(row["cl"]))
    ts_a = np.array(ts)
    cds_a = np.array(cds)
    cls_a = np.array(cls)

    mask = ts_a >= 35.0
    t_win = ts_a[mask]
    cl_win = cls_a[mask] - np.mean(cls_a[mask])
    dt_s = float(np.median(np.diff(t_win)))
    freqs = np.fft.rfftfreq(len(cl_win), d=dt_s)
    amp = np.abs(np.fft.rfft(cl_win)) * 2.0 / len(cl_win)
    # Ignore DC bin.
    peak_idx = int(np.argmax(amp[1:]) + 1)
    st_fft = float(freqs[peak_idx])
    print(f"FFT cross-check: St_fft = {st_fft:.4f} (zero-crossing St = {m['strouhal']:.4f})")

    # Load wake snapshot across all rank CSVs.
    xs, zs, vxs, vzs = [], [], [], []
    for snap in sorted(OUT_DIR.glob("wake_snapshot_r*.csv")):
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
    ax1.axhspan(CD_BAND[0], CD_BAND[1], color="#2ca02c", alpha=0.14, label="Ref band [1.20, 1.65]")
    ax1.axhline(1.44, color="#d62728", ls="--", lw=1.0, label="Tafuni (2018) ~1.44")
    ax1.axhline(1.36, color="#ff7f0e", ls=":", lw=1.1, label="Marrone (2013) 1.36")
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
    ax2.set_title(f"Lift Shedding ($St$ = {m['strouhal']:.4f}, FFT = {st_fft:.4f})")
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

    ok = (
        CD_BAND[0] <= m["cd_mean"] <= CD_BAND[1]
        and ST_BAND[0] <= m["strouhal"] <= ST_BAND[1]
        and m["cl_rms"] >= CL_RMS_MIN
    )
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
