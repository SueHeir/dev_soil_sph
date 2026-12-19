#!/usr/bin/env python3
"""Open-channel Poiseuille validation sweep (Tafuni et al. 2018 open buffers).

Runs coarse (H/dx = 10), fine (H/dx = 16), and negative-control (3x viscosity)
configs, verifies analytical parabolic velocity and linear axial pressure drop,
and regenerates `plots/open_channel_poiseuille_validation.png`.
"""

from __future__ import annotations

import csv
import re
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PLOTS_DIR = HERE / "plots"


def parse_metrics(stdout: str) -> dict[str, float]:
    keys = [
        "n_fluid",
        "total_spawned",
        "total_removed",
        "vel_rel_l2",
        "v_max_meas",
        "v_max_exact",
        "dp_dx_meas",
        "dp_dx_exact",
        "dp_dx_rel_err",
        "max_transverse",
        "rho_min",
        "rho_max",
        "sum_ke",
    ]
    out: dict[str, float] = {}
    for k in keys:
        m = re.search(rf"{k}:\s+([0-9eE.+\-]+)", stdout)
        if not m:
            raise RuntimeError(f"failed to parse {k} from output:\n{stdout}")
        out[k] = float(m.group(1))
    return out


def load_csv(path: Path, xcol: str, y1: str, y2: str) -> tuple[list[float], list[float], list[float]]:
    xs, a, b = [], [], []
    with path.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            xs.append(float(row[xcol]))
            a.append(float(row[y1]))
            b.append(float(row[y2]))
    return xs, a, b


def main() -> int:
    print("=== building bench_open_channel_poiseuille (--release) ===", flush=True)
    subprocess.run(
        ["cargo", "build", "--release", "--example", "bench_open_channel_poiseuille"],
        cwd=ROOT,
        check=True,
    )
    binary = ROOT / "target" / "release" / "examples" / "bench_open_channel_poiseuille"

    cases = [
        ("coarse", HERE / "config.toml"),
        ("fine", HERE / "config_fine.toml"),
        ("negctl", HERE / "config_negctl.toml"),
    ]
    results: dict[str, dict[str, float]] = {}
    all_ok = True

    for label, cfg in cases:
        print(f"=== running {label} ({cfg.name}) ===", flush=True)
        proc = subprocess.run([str(binary), str(cfg)], cwd=ROOT, capture_output=True, text=True)
        print(proc.stdout.strip())
        if proc.stderr.strip():
            print(proc.stderr.strip(), file=sys.stderr)
        if proc.returncode != 0:
            print(f"FAIL: {label} exited with {proc.returncode}")
            all_ok = False
        else:
            results[label] = parse_metrics(proc.stdout)

    if not all_ok:
        return 1

    # Regenerate validation plot from coarse and fine CSV outputs.
    PLOTS_DIR.mkdir(parents=True, exist_ok=True)
    zc, vxc, vxe = load_csv(HERE / "out_coarse" / "profile.csv", "z", "vx_sph", "vx_exact")
    zf, vxf, _ = load_csv(HERE / "out_fine" / "profile.csv", "z", "vx_sph", "vx_exact")
    xc, pc, pe = load_csv(HERE / "out_coarse" / "pressure.csv", "x", "p_sph", "p_exact")
    xf, pf, _ = load_csv(HERE / "out_fine" / "pressure.csv", "x", "p_sph", "p_exact")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.3), dpi=150)

    ax1.plot([v * 1e3 for v in vxe], [z * 1e3 for z in zc], "k-", lw=2.0, label="Analytical Poiseuille")
    ax1.plot(
        [v * 1e3 for v in vxc],
        [z * 1e3 for z in zc],
        "o",
        ms=6,
        label=f"SPH H/Δ=10 (L2={results['coarse']['vel_rel_l2']*100:.2f}%)",
    )
    ax1.plot(
        [v * 1e3 for v in vxf],
        [z * 1e3 for z in zf],
        "s",
        ms=4.5,
        label=f"SPH H/Δ=16 (L2={results['fine']['vel_rel_l2']*100:.2f}%)",
    )
    ax1.set_xlabel("Axial velocity $u_x$ [mm/s]")
    ax1.set_ylabel("Channel height $z$ [mm]")
    ax1.set_title("Open-Channel Poiseuille Velocity Profile")
    ax1.grid(True, alpha=0.3)
    ax1.legend(fontsize=8.5)

    ax2.plot([x * 1e3 for x in xc], pe, "k-", lw=2.0, label="Analytical $p(x) = p_{out} + (8\\mu U_{max}/H^2)(L-x)$")
    ax2.plot(
        [x * 1e3 for x in xc],
        pc,
        "o",
        ms=5,
        label=f"SPH H/Δ=10 (dp/dx err={results['coarse']['dp_dx_rel_err']*100:.2f}%)",
    )
    ax2.plot(
        [x * 1e3 for x in xf],
        pf,
        "s",
        ms=4,
        label=f"SPH H/Δ=16 (dp/dx err={results['fine']['dp_dx_rel_err']*100:.2f}%)",
    )
    ax2.set_xlabel("Axial coordinate $x$ [mm]")
    ax2.set_ylabel("Pressure $p$ [Pa]")
    ax2.set_title("Self-Developed Viscous Pressure Drop ($g = 0$)")
    ax2.grid(True, alpha=0.3)
    ax2.legend(fontsize=8.0)

    fig.tight_layout()
    plot_path = PLOTS_DIR / "open_channel_poiseuille_validation.png"
    fig.savefig(plot_path)
    plt.close(fig)
    print(f"Wrote {plot_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
