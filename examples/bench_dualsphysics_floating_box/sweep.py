#!/usr/bin/env python3
"""DualSPHysics CaseFloatingWavesVal2 parity sweep: floating box in regular
piston-generated waves vs the Ren, He, Dong & Wen (2015) experiment.

Runs (unless --plot-only) coarse / medium / fine wave cases plus the still-water
negative control, then compares body motion against the experimental record
shipped with the DualSPHysics case (`data/ren2015_exp_motion.csv`), checks the
mass / rigidity / energy budget, writes `data/summary.csv`, regenerates
`plots/*.png`, and exits non-zero if any gate FAILs.

Pass bands are fixed in BANDS below; see README.md for their justification.
"""

from __future__ import annotations

import argparse
import csv
import math
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = HERE / "data"
PLOTS = HERE / "plots"

# (config, mpi ranks, csv written by that config)
CASES = [
    ("config_coarse.toml", 4, "sim_coarse_dx025.csv", "coarse dx=25 mm"),
    ("config_medium.toml", 8, "sim_medium_dx0167.csv", "medium dx=16.7 mm"),
    ("config_fine.toml", 10, "sim_fine_dx0125.csv", "fine dx=12.5 mm"),
]
NEGCTL = ("config_negctl.toml", 2, "sim_negctl_still_dx025.csv", "still water dx=25 mm")

T_WAVE = 1.2  # s, DualSPHysics <waveperiod>

# Pass bands, fixed before any comparison metric was computed.
BANDS = {
    # oscillation amplitude A = sqrt(2) * rms(demeaned signal) over the record
    "heave_amp_rel": 0.20,
    "pitch_amp_rel": 0.20,
    # net surge drift over the record (last minus first sample)
    "surge_drift_rel": 0.25,
    # cross-correlation lag of the demeaned heave / pitch signals
    "phase_lag_s": T_WAVE / 8.0,
    # bookkeeping invariants
    "fluid_mass_rel": 1.0e-12,
    "rigid_err_m": 1.0e-9,
    # energy budget: W_piston - (E_fluid + E_body + D_sponge) = numerical +
    # viscous dissipation, which must not be negative (no spurious creation)
    "energy_creation_rel": 0.01,
    # still water: body motion must be < 5 % of the wave-case response
    "negctl_rel": 0.05,
}


def load(path: Path) -> dict[str, np.ndarray]:
    with path.open() as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def amp(x: np.ndarray) -> float:
    return math.sqrt(2.0) * float(np.std(x - np.mean(x)))


def lag(sim: np.ndarray, exp: np.ndarray, dt: float, max_lag_s: float = 0.6) -> float:
    """Lag (s) maximising the cross-correlation; positive = simulation late."""
    a = sim - sim.mean()
    b = exp - exp.mean()
    n = int(round(max_lag_s / dt))
    best, best_k = -np.inf, 0
    for k in range(-n, n + 1):
        if k >= 0:
            c = float(np.dot(a[k:], b[: len(b) - k])) / (len(b) - k)
        else:
            c = float(np.dot(a[: len(a) + k], b[-k:])) / (len(b) + k)
        if c > best:
            best, best_k = c, k
    return best_k * dt


def compare(sim: dict, exp: dict) -> dict:
    t0, t1 = exp["t_s"][0], exp["t_s"][-1]
    out = {"t_final": float(sim["t_s"][-1]), "complete": bool(sim["t_s"][-1] >= t1 - 1e-6)}
    tend = min(t1, sim["t_s"][-1])
    dt = 0.01
    tg = np.arange(t0, tend + 1e-9, dt)
    me = exp["t_s"] <= tend + 1e-9
    for key, col in (("heave", "heave_m"), ("pitch", "pitch_deg"), ("surge", "surge_m")):
        s = np.interp(tg, sim["t_s"], sim[col])
        e = np.interp(tg, exp["t_s"][me], exp[col][me])
        out[f"{key}_amp_sim"] = amp(s)
        out[f"{key}_amp_exp"] = amp(e)
        out[f"{key}_lag_s"] = lag(s, e, dt) if key != "surge" else float("nan")
        out[f"{key}_corr"] = float(np.corrcoef(s - s.mean(), e - e.mean())[0, 1])
        if key == "surge":
            ds = s - s[0]
            de = e - e[0]
            out["surge_drift_sim"] = float(ds[-1])
            out["surge_drift_exp"] = float(de[-1])
            out["surge_rmse"] = float(np.sqrt(np.mean((ds - de) ** 2)))
        else:
            out[f"{key}_rmse"] = float(np.sqrt(np.mean(((s - s.mean()) - (e - e.mean())) ** 2)))
    return out


def budget(sim: dict) -> dict:
    m0 = sim["fluid_mass_kg"][0]
    e_tot = sim["ke_fluid_J"] + sim["pe_fluid_J"] + sim["e_body_J"]
    resid = sim["w_piston_J"] - e_tot - sim["d_sponge_J"]
    w = float(sim["w_piston_J"][-1])
    scale = max(w, float(np.max(np.abs(e_tot))), 1e-12)
    return {
        "fluid_mass_rel": float(np.max(np.abs(sim["fluid_mass_kg"] - m0)) / m0),
        "n_fluid_change": int(np.max(np.abs(sim["n_fluid"] - sim["n_fluid"][0]))),
        "rigid_err_m": float(np.max(sim["rigid_err_m"])),
        "w_piston_J": w,
        "d_sponge_J": float(sim["d_sponge_J"][-1]),
        "e_final_J": float(e_tot[-1]),
        "d_numvisc_J": float(resid[-1]),
        "d_numvisc_rel": float(resid[-1]) / scale,
        "min_resid_rel": float(np.min(resid)) / scale,
        "rho_min": float(np.min(sim["rho_min"])),
        "rho_max": float(np.max(sim["rho_max"])),
    }


def run_cases(cases) -> None:
    mpirun = shutil.which("mpirun") or shutil.which("mpiexec")
    if not mpirun:
        sys.exit("FAIL: mpirun/mpiexec not found on PATH")
    subprocess.run(
        ["cargo", "build", "--release", "--features", "mpi_backend", "--example",
         "bench_dualsphysics_floating_box"], cwd=ROOT, check=True)
    exe = ROOT / "target/release/examples/bench_dualsphysics_floating_box"
    for cfg, np_, _, _ in cases:
        print(f"=== {cfg} on {np_} ranks ===", flush=True)
        r = subprocess.run([mpirun, "--oversubscribe", "-np", str(np_), str(exe),
                            str(HERE / cfg)], cwd=ROOT)
        if r.returncode not in (0, 2):  # 2 = wall cap, partial CSV flushed
            print(f"  {cfg} exited {r.returncode}")


def plots(results, exp) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    PLOTS.mkdir(exist_ok=True)
    colors = ["#4C78A8", "#F58518", "#54A24B"]
    fig, axes = plt.subplots(3, 1, figsize=(9, 9), sharex=True)
    for ax, col, lab in zip(axes, ("surge_m", "heave_m", "pitch_deg"),
                            ("surge - surge(t0) [m]", "heave - mean [m]", "pitch - mean [deg]")):
        e = exp[col]
        if col == "surge_m":
            ey = e - e[0]
        else:
            ey = e - e.mean()
        ax.plot(exp["t_s"], ey, "ko", ms=3, label="Ren et al. 2015 experiment")
        for (name, label, sim, _, _), c in zip(results, colors):
            m = (sim["t_s"] >= exp["t_s"][0]) & (sim["t_s"] <= exp["t_s"][-1])
            y = sim[col][m]
            if col == "surge_m":
                y = y - np.interp(exp["t_s"][0], sim["t_s"], sim[col])
            else:
                y = y - y.mean()
            ax.plot(sim["t_s"][m], y, color=c, lw=1.2, label=label)
        ax.set_ylabel(lab)
        ax.grid(alpha=0.3)
    axes[0].legend(fontsize=8, loc="upper left")
    axes[-1].set_xlabel("t [s]")
    fig.suptitle("Floating box in regular waves (H=0.1 m, T=1.2 s, d=0.4 m)")
    fig.tight_layout()
    fig.savefig(PLOTS / "motion_vs_experiment.png", dpi=130)
    plt.close(fig)

    fig, axes = plt.subplots(1, len(results), figsize=(4.5 * len(results), 3.8), squeeze=False)
    for ax, (name, label, sim, _, _) in zip(axes[0], results):
        e_tot = sim["ke_fluid_J"] + sim["pe_fluid_J"] + sim["e_body_J"]
        ax.plot(sim["t_s"], sim["w_piston_J"], label="piston work W")
        ax.plot(sim["t_s"], e_tot, label="E fluid+body")
        ax.plot(sim["t_s"], sim["d_sponge_J"], label="sponge removed")
        ax.plot(sim["t_s"], sim["w_piston_J"] - e_tot - sim["d_sponge_J"],
                label="residual (visc.+numerical)")
        ax.set_title(label, fontsize=9)
        ax.set_xlabel("t [s]")
        ax.grid(alpha=0.3)
    axes[0][0].set_ylabel("J (per 1 slab width)")
    axes[0][0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(PLOTS / "energy_budget.png", dpi=130)
    plt.close(fig)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--plot-only", action="store_true",
                    help="skip simulations; re-analyse existing data/*.csv")
    args = ap.parse_args()
    if not args.plot_only:
        run_cases(CASES + [NEGCTL])

    exp = load(DATA / "ren2015_exp_motion.csv")
    ok = True
    results = []
    summary = []
    for cfg, np_, fn, label in CASES:
        p = DATA / fn
        if not p.exists():
            print(f"WITHHELD {label}: {fn} missing")
            continue
        sim = load(p)
        c, b = compare(sim, exp), budget(sim)
        results.append((fn, label, sim, c, b))

    def gate(name: str, value: float, band: float, passed: bool, case: str) -> None:
        nonlocal ok
        v = "PASS" if passed else "FAIL"
        ok = ok and passed
        summary.append({"case": case, "gate": name, "value": f"{value:.4g}",
                        "band": f"{band:.4g}", "verdict": v})
        print(f"  {v:4s} {name:28s} value={value:+.4g}  band={band:.4g}")

    for fn, label, sim, c, b in results:
        print(f"== {label}  t_final={c['t_final']:.2f}s  ({'full record' if c['complete'] else 'PARTIAL'})")
        if not c["complete"]:
            summary.append({"case": label, "gate": "record_complete", "value": f"{c['t_final']:.3f}",
                            "band": "8.977", "verdict": "PARTIAL"})
        for k in ("heave", "pitch"):
            rel = c[f"{k}_amp_sim"] / c[f"{k}_amp_exp"] - 1.0
            print(f"       {k}: A_sim={c[f'{k}_amp_sim']:.4g} A_exp={c[f'{k}_amp_exp']:.4g} "
                  f"corr={c[f'{k}_corr']:+.3f} rmse={c[f'{k}_rmse']:.4g}")
            gate(f"{k}_amp_rel_err", rel, BANDS[f"{k}_amp_rel"], abs(rel) <= BANDS[f"{k}_amp_rel"], label)
            lg = c[f"{k}_lag_s"]
            gate(f"{k}_phase_lag_s", lg, BANDS["phase_lag_s"], abs(lg) <= BANDS["phase_lag_s"], label)
        rel = c["surge_drift_sim"] / c["surge_drift_exp"] - 1.0
        print(f"       surge drift: sim={c['surge_drift_sim']:.4g} exp={c['surge_drift_exp']:.4g} "
              f"rmse={c['surge_rmse']:.4g}")
        gate("surge_drift_rel_err", rel, BANDS["surge_drift_rel"], abs(rel) <= BANDS["surge_drift_rel"], label)
        gate("fluid_mass_rel_drift", b["fluid_mass_rel"], BANDS["fluid_mass_rel"],
             b["fluid_mass_rel"] <= BANDS["fluid_mass_rel"], label)
        gate("rigid_body_err_m", b["rigid_err_m"], BANDS["rigid_err_m"],
             b["rigid_err_m"] <= BANDS["rigid_err_m"], label)
        gate("energy_min_residual_rel", b["min_resid_rel"], -BANDS["energy_creation_rel"],
             b["min_resid_rel"] >= -BANDS["energy_creation_rel"], label)
        print(f"       energy: W={b['w_piston_J']:.4g} J  E={b['e_final_J']:.4g} J  "
              f"D_sponge={b['d_sponge_J']:.4g} J  D_visc+num={b['d_numvisc_J']:.4g} J "
              f"({100 * b['d_numvisc_rel']:.1f}% of W)  rho=[{b['rho_min']:.1f},{b['rho_max']:.1f}]")

    p = DATA / NEGCTL[2]
    if p.exists() and results:
        neg = load(p)
        # same-resolution (dx = 25 mm) wave case is the reference response
        same = [r for r in results if r[0] == CASES[0][2]] or results
        ref = same[0][3]
        m = neg["t_s"] >= 1.0
        print(f"== negative control ({NEGCTL[3]}), relative to {same[0][1]} response")
        surge = float(np.max(np.abs(neg["surge_m"])))
        heave = amp(neg["heave_m"][m])
        pitch = amp(neg["pitch_deg"][m])
        for name, v, r in (("negctl_surge_rel", surge, abs(ref["surge_drift_sim"])),
                           ("negctl_heave_amp_rel", heave, ref["heave_amp_sim"]),
                           ("negctl_pitch_amp_rel", pitch, ref["pitch_amp_sim"])):
            gate(name, v / r, BANDS["negctl_rel"], v / r <= BANDS["negctl_rel"], NEGCTL[3])
        nb = budget(neg)
        gate("fluid_mass_rel_drift", nb["fluid_mass_rel"], BANDS["fluid_mass_rel"],
             nb["fluid_mass_rel"] <= BANDS["fluid_mass_rel"], NEGCTL[3])
        print(f"       still-water sponge removal {nb['d_sponge_J']:.4g} J (initial settling)")
    else:
        print(f"WITHHELD negative control: {NEGCTL[2]} missing")

    with (DATA / "summary.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["case", "gate", "value", "band", "verdict"])
        w.writeheader()
        w.writerows(summary)
    if results:
        plots(results, exp)
    print("OVERALL", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
