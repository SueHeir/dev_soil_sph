#!/usr/bin/env python3
"""Plot and verify Lube et al. (2005) PRE 72:041301 granular column collapse results.

Reads the CSV outputs emitted by `bench_lube2005_granular_collapse` across the
aspect-ratio sweep (a = 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0 plus a=2 negctl),
computes all four Lube et al. (2005) quantitative observables, writes
`plots/lube2005_results.csv`, and generates:
  - `plots/lube2005_scaling.png`  (runout, height, collapse duration, D(T))
  - `plots/lube2005_profiles.png` (transient h(x,t) + self-similar final h/H_inf)
"""

from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from toml_compat import load_toml  # noqa: E402  (tomllib -> tomli -> subset reader)


ROOT = Path(__file__).resolve().parent
PLOTS = ROOT / "plots"
GRAVITY = 9.81
FIXED_TOE_THRESHOLD = 0.002  # m, diagnostic resolution-independent toe

CASES = [
    ("a=0.5", "config_a0p5.toml", "res_a0p5", "accept"),
    ("a=1.0", "config_a1.toml", "res_a1", "accept"),
    ("a=1.5", "config_a1p5.toml", "res_a1p5", "accept"),
    ("a=2.0", "config_a2.toml", "res_a2", "accept"),
    ("a=3.0", "config_a3.toml", "res_a3", "accept"),
    ("a=5.0", "config_a5.toml", "res_a5", "accept"),
    ("a=7.0", "config_a7.toml", "res_a7", "accept"),
    ("a=2.0 neg", "config_negctl.toml", "res_negctl", "reject"),
]

# a = 0.5 matched vertical-resolution study: identical physics and geometry,
# only the particle spacing (and dt, at fixed c_s*dt/dx = 0.25) changes.
RESOLUTION_CASES = [
    ("dx=4 mm", "config_a0p5.toml", "res_a0p5"),
    ("dx=3 mm", "config_a0p5_dx3.toml", "res_a0p5_dx3"),
    ("dx=2 mm", "config_a0p5_dx2.toml", "res_a0p5_dx2"),
]


def column_geometry(config_path: Path) -> tuple[float, float, float]:
    data = load_toml(config_path)
    for insert in data["sph"]["insert"]:
        if insert.get("frozen", False):
            continue
        xmin, _, zmin = insert["region_min"]
        xmax, _, zmax = insert["region_max"]
        return max(abs(xmin), abs(xmax)), zmax - zmin, float(insert["spacing"])
    raise RuntimeError(f"no fluid insert in {config_path}")


def lube_runout_band(a: float) -> tuple[float, float]:
    if a <= 1.8:
        return 0.85 * 1.2 * a, 1.15 * 1.6 * a
    if a >= 2.8:
        return 0.85 * 1.9 * a ** (2.0 / 3.0), 1.15 * 2.2 * a ** (2.0 / 3.0)
    w = (a - 1.8) / (2.8 - 1.8)
    lo = (1.0 - w) * (0.85 * 1.2 * a) + w * (0.85 * 1.9 * a ** (2.0 / 3.0))
    hi = (1.0 - w) * (1.15 * 1.6 * a) + w * (1.15 * 2.2 * a ** (2.0 / 3.0))
    return lo, hi


def lube_height_band(a: float) -> tuple[float, float]:
    if a <= 1.15:
        return 0.85 * a, 1.15 * a
    return 0.85 * 1.0 * a**0.4, 1.15 * 1.1 * a**0.4


def lube_duration_band(a: float) -> tuple[float, float]:
    target = 3.3 * math.sqrt(a)
    return 0.75 * target, 1.25 * target


def in_band(val: float, band: tuple[float, float]) -> bool:
    return band[0] <= val <= band[1]


def load_profile(path: Path) -> tuple[np.ndarray, np.ndarray]:
    xs, hs = [], []
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            xs.append(float(row["x"]))
            hs.append(float(row["h"]))
    return np.asarray(xs), np.asarray(hs)


def load_front_history(path: Path) -> dict[str, np.ndarray]:
    cols: dict[str, list[float]] = {}
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        assert reader.fieldnames is not None
        for f in reader.fieldnames:
            cols[f] = []
        for row in reader:
            for f in reader.fieldnames:
                cols[f].append(float(row[f]))
    return {k: np.asarray(v) for k, v in cols.items()}


def load_transient_profiles(path: Path) -> dict[str, tuple[float, float, np.ndarray, np.ndarray]]:
    snaps: dict[str, tuple[float, float, list[float], list[float]]] = {}
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            lbl = row["label"]
            if lbl not in snaps:
                snaps[lbl] = (float(row["t"]), float(row["t_over_tref"]), [], [])
            snaps[lbl][2].append(float(row["x"]))
            snaps[lbl][3].append(float(row["h"]))
    return {
        k: (t, tr, np.asarray(xs), np.asarray(hs))
        for k, (t, tr, xs, hs) in snaps.items()
    }


def contiguous_toe(xs: np.ndarray, hs: np.ndarray, h_toe: float) -> float:
    """Walk outward from x = 0 on both sides, stopping at >= 2 consecutive empty bins."""
    def walk(sign: float) -> float:
        pts = sorted((sign * float(x), float(h)) for x, h in zip(xs, hs) if sign * float(x) >= 0.0)
        last_x, gap = 0.0, 0
        for xp, h in pts:
            if h >= h_toe:
                last_x = xp
                gap = 0
            else:
                gap += 1
                if gap >= 2:
                    break
        return last_x
    return max(walk(1.0), walk(-1.0))


def measure_arrest_time(t: np.ndarray, x_front: np.ndarray, l0: float, toe: float, frac: float) -> float:
    dx_inf = toe - l0
    if dx_inf <= 0.0:
        return 0.0
    target = l0 + frac * dx_inf
    idx = np.where(x_front >= target)[0]
    if len(idx) == 0:
        return float(t[-1])
    return float(t[idx[0]])


def compute_area_n(xs: np.ndarray, hs: np.ndarray, toe: float, h_max: float) -> float:
    if toe <= 0.0 or h_max <= 0.0 or len(xs) < 2:
        return 0.0
    dx = float(xs[1] - xs[0])
    mask = np.abs(xs) <= toe + 0.5 * dx
    return float(np.sum(hs[mask]) * dx / (2.0 * toe * h_max))


def sym_profile(xs: np.ndarray, hs: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Fold symmetric x in [-span, +span] to x >= 0 by averaging +/- x."""
    pos_mask = xs >= 0.0
    x_pos = xs[pos_mask]
    h_pos = hs[pos_mask]
    h_neg = np.interp(-x_pos, xs, hs)
    return x_pos, 0.5 * (h_pos + h_neg)


def measure_case(cfg_name: str, res_dir: str) -> dict:
    """Compute all four Lube (2005) observables for one run directory."""
    l0, h0, spacing = column_geometry(ROOT / cfg_name)
    a = h0 / l0
    rdir = ROOT / res_dir
    xs, hs = load_profile(rdir / "profile.csv")
    fh = load_front_history(rdir / "front_history.csv")
    tp = load_transient_profiles(rdir / "transient_profiles.csv")

    h_max = float(np.max(hs))
    toe = contiguous_toe(xs, hs, 0.5 * spacing)
    t_scale = math.sqrt(l0 / GRAVITY)
    # Use front_reach time series (matches contiguous monolayer front to <2 mm)
    r_inf = float(fh["front_reach"][-1])
    t95 = measure_arrest_time(fh["t"], fh["front_reach"], l0, r_inf, 0.95)
    t98 = measure_arrest_time(fh["t"], fh["front_reach"], l0, r_inf, 0.98)
    area_n = compute_area_n(xs, hs, toe, h_max)
    runout_n = (toe - l0) / l0
    height_n = h_max / l0
    t95_n = t95 / t_scale
    r_band = lube_runout_band(a)
    h_band = lube_height_band(a)
    t_band = lube_duration_band(a)
    an_ok = (a <= 2.8) or (0.30 <= area_n <= 0.44)
    band_accept = (
        in_band(runout_n, r_band)
        and in_band(height_n, h_band)
        and in_band(t95_n, t_band)
        and an_ok
    )
    return {
        "l0": l0, "h0": h0, "a": a, "spacing": spacing,
        "xs": xs, "hs": hs, "fh": fh, "tp": tp,
        "h_max": h_max, "toe": toe, "r_inf": r_inf,
        "runout_n": runout_n, "height_n": height_n,
        "reach_n": (r_inf - l0) / l0,
        # Resolution-independent toe: fixed absolute 2 mm threshold (= the
        # 0.5*dx threshold of the dx = 4 mm baseline), diagnostic only.
        "runout_fixed2mm_n": (contiguous_toe(xs, hs, FIXED_TOE_THRESHOLD) - l0) / l0,
        "t95_n": t95_n, "t98_n": t98 / t_scale, "area_n": area_n,
        "r_band": r_band, "h_band": h_band, "t_band": t_band,
        "band_accept": band_accept,
    }


def fit_power_law_extrapolation(h: np.ndarray, f: np.ndarray) -> tuple[float, float]:
    """Three-point generalized Richardson fit f(h) = f_inf + C h^p.

    Solves for p by bisection on the exact ratio condition (works for a
    non-constant refinement ratio). Returns (f_inf, p); (nan, nan) when the
    three values are not monotone in h, or when the fitted order lies outside
    [0.5, 4] (ladder not in the asymptotic range).
    """
    order = np.argsort(h)[::-1]  # coarse -> fine
    h1, h2, h3 = (float(h[i]) for i in order)
    f1, f2, f3 = (float(f[i]) for i in order)
    d12, d23 = f1 - f2, f2 - f3
    if d12 == 0.0 or d23 == 0.0 or (d12 > 0) != (d23 > 0):
        return float("nan"), float("nan")
    target = d12 / d23

    def g(p: float) -> float:
        return (h1**p - h2**p) / (h2**p - h3**p) - target

    lo, hi = 0.05, 8.0
    if g(lo) * g(hi) > 0.0:
        return float("nan"), float("nan")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(lo) * g(mid) <= 0.0:
            hi = mid
        else:
            lo = mid
    p = 0.5 * (lo + hi)
    if not 0.5 <= p <= 4.0:
        # Outside any plausible SPH convergence order: the ladder is not in
        # the asymptotic range (or the changes are noise), so do not report.
        return float("nan"), p
    c = d23 / (h2**p - h3**p)
    return f3 - c * h3**p, p


def resolution_study() -> list[dict[str, str]]:
    """a = 0.5 dx = 4/3/2 mm (6/8/12 layers) ladder: CSV + figure."""
    rows = []
    runs = []
    for label, cfg_name, res_dir in RESOLUTION_CASES:
        m = measure_case(cfg_name, res_dir)
        layers = int(round(m["h0"] / m["spacing"]))
        runs.append((label, layers, m))
        rows.append(
            {
                "case": label,
                "config": cfg_name,
                "spacing_mm": f"{m['spacing'] * 1e3:.1f}",
                "layers": str(layers),
                "aspect": f"{m['a']:.2f}",
                "runout_n": f"{m['runout_n']:.3f}",
                "runout_lo": f"{m['r_band'][0]:.3f}",
                "runout_hi": f"{m['r_band'][1]:.3f}",
                "runout_fixed2mm_n": f"{m['runout_fixed2mm_n']:.3f}",
                "reach_n": f"{m['reach_n']:.3f}",
                "height_n": f"{m['height_n']:.3f}",
                "height_lo": f"{m['h_band'][0]:.3f}",
                "height_hi": f"{m['h_band'][1]:.3f}",
                "t_inf_n": f"{m['t95_n']:.3f}",
                "t98_n": f"{m['t98_n']:.3f}",
                "t_inf_lo": f"{m['t_band'][0]:.3f}",
                "t_inf_hi": f"{m['t_band'][1]:.3f}",
                "area_n": f"{m['area_n']:.3f}",
                "run_result": "PASS" if m["band_accept"] else "FAIL",
            }
        )

    dx = np.array([m["spacing"] for _, _, m in runs])
    extrap = {}
    for key in ("runout_n", "height_n", "t95_n"):
        extrap[key] = fit_power_law_extrapolation(dx, np.array([m[key] for _, _, m in runs]))

    path = PLOTS / "lube2005_a0p5_resolution.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        # Diagnostic-only extrapolated row (never gated).
        ext = {k: "" for k in rows[0]}
        ext.update(
            {
                "case": "extrapolated dx->0 (diagnostic)",
                "spacing_mm": "0.0",
                "runout_n": f"{extrap['runout_n'][0]:.3f}",
                "height_n": f"{extrap['height_n'][0]:.3f}",
                "t_inf_n": f"{extrap['t95_n'][0]:.3f}",
                "run_result": "DIAG",
            }
        )
        writer.writerow(ext)

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2), constrained_layout=True)
    layers = np.array([n for _, n, _ in runs], dtype=float)
    lay_grid = np.linspace(0.0, 13.0, 2)
    m0 = runs[0][2]
    panels = (
        (axes[0, 0], "runout_n", m0["r_band"], "(L∞ − L0)/L0", "(a) Runout vs vertical layers (Lube Eq. 3 band)", "#cfe4ff", 1.2 * 0.5),
        (axes[0, 1], "height_n", m0["h_band"], "H∞/L0", "(b) Final height vs layers (Lube Eq. 6 band)", "#d1fae5", 0.5),
        (axes[1, 0], "t95_n", m0["t_band"], "t∞/√(L0/g)", "(c) Duration (t95) vs layers (Lube Eq. 17 band)", "#fef3c7", 3.3 * math.sqrt(0.5)),
    )
    for ax, key, band, ylab, title, col, centre in panels:
        ax.fill_between(lay_grid, band[0], band[1], color=col, alpha=0.7, label="Lube 2005 band")
        ax.axhline(centre, color="k", lw=1.2, label=f"Lube Series A centre {centre:.3f}")
        vals = np.array([m[key] for _, _, m in runs])
        ok = [m["band_accept"] for _, _, m in runs]
        ax.plot(layers, vals, color="#374151", lw=1.0)
        for n, v, good in zip(layers, vals, ok):
            ax.scatter([n], [v], s=60, zorder=5, color="#15803d" if good else "#dc2626")
        f_inf, p = extrap[key]
        if math.isfinite(f_inf):
            ax.axhline(f_inf, color="#7c3aed", ls="--", lw=1.2, label=f"Richardson dx→0: {f_inf:.3f} (p={p:.2f})")
        if key == "runout_n":
            reach = np.array([m["reach_n"] for _, _, m in runs])
            ax.plot(layers, reach, "s:", color="#6b7280", ms=5, label="outermost-particle reach (diag)")
            fixed = np.array([m["runout_fixed2mm_n"] for _, _, m in runs])
            ax.plot(layers, fixed, "^--", color="#0891b2", ms=5, label="toe at fixed 2 mm threshold (diag)")
        ax.set_xlim(4.0, 13.0)
        ax.set_xlabel("Vertical particle layers over H0 = 24 mm (H0/dx)")
        ax.set_ylabel(ylab)
        ax.set_title(title)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=7.5, loc="best")

    ax = axes[1, 1]
    colors = ("#dc2626", "#d97706", "#2563eb")
    for (label, n, m), col in zip(runs, colors):
        xp, hp = sym_profile(m["xs"], m["hs"])
        ax.plot(xp / m["l0"], hp / m["l0"], color=col, lw=1.6, label=f"{label} ({n} layers), toe {m['runout_n'] + 1:.3f}")
    l0 = m0["l0"]
    ax.plot([0, 1, 1], [0.5, 0.5, 0.0], color="#111827", ls="--", lw=1.0, label="initial column")
    for xv, ls, lab in ((1.0 + 1.2 * 0.5, "-", "Series A 1+1.2a"), (1.0 + m0["r_band"][0], ":", "band lower edge")):
        ax.axvline(xv, color="#6b7280", ls=ls, lw=1.0, label=lab)
    ax.set_xlim(0.0, 2.0)
    ax.set_ylim(0.0, 0.6)
    ax.set_xlabel("x / L0")
    ax.set_ylabel("h(x) / L0")
    ax.set_title("(d) Final a = 0.5 deposits by resolution")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.5, loc="upper right")
    fig.savefig(PLOTS / "lube2005_a0p5_resolution.png", dpi=170)
    plt.close(fig)
    print(f"Wrote {path}")
    print(f"Wrote {PLOTS / 'lube2005_a0p5_resolution.png'}")
    return rows


def main() -> None:
    PLOTS.mkdir(exist_ok=True)
    rows = []
    histories: dict[str, tuple[float, float, float, dict[str, np.ndarray]]] = {}
    profiles: dict[str, tuple[float, float, float, float, np.ndarray, np.ndarray]] = {}
    transients: dict[str, dict[str, tuple[float, float, np.ndarray, np.ndarray]]] = {}

    for label, cfg_name, res_dir, expect in CASES:
        m = measure_case(cfg_name, res_dir)
        l0, a, spacing = m["l0"], m["a"], m["spacing"]
        xs, hs, fh, tp = m["xs"], m["hs"], m["fh"], m["tp"]
        h_max, toe = m["h_max"], m["toe"]
        runout_n, height_n = m["runout_n"], m["height_n"]
        t95_n, t98_n, area_n = m["t95_n"], m["t98_n"], m["area_n"]
        r_band, h_band, t_band = m["r_band"], m["h_band"], m["t_band"]
        band_accept = m["band_accept"]
        passed = band_accept if expect == "accept" else not band_accept

        rows.append(
            {
                "case": label,
                "config": cfg_name,
                "aspect": f"{a:.2f}",
                "expectation": expect,
                "runout_n": f"{runout_n:.3f}",
                "runout_lo": f"{r_band[0]:.3f}",
                "runout_hi": f"{r_band[1]:.3f}",
                "height_n": f"{height_n:.3f}",
                "height_lo": f"{h_band[0]:.3f}",
                "height_hi": f"{h_band[1]:.3f}",
                "t_inf_n": f"{t95_n:.3f}",
                "t98_n": f"{t98_n:.3f}",
                "t_inf_lo": f"{t_band[0]:.3f}",
                "t_inf_hi": f"{t_band[1]:.3f}",
                "area_n": f"{area_n:.3f}",
                "band_verdict": "accept" if band_accept else "reject",
                "run_result": "PASS" if passed else "FAIL",
            }
        )
        histories[label] = (a, l0, toe, fh)
        profiles[label] = (a, l0, toe, h_max, xs, hs)
        transients[label] = tp

    csv_path = PLOTS / "lube2005_results.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    # ── Figure 1: 4-panel scaling laws & front kinematics ────────────────────
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2), constrained_layout=True)
    a_grid = np.linspace(0.4, 7.5, 300)

    # Panel (a): Dimensionless runout
    ax = axes[0, 0]
    r_lo = np.array([lube_runout_band(a)[0] for a in a_grid])
    r_hi = np.array([lube_runout_band(a)[1] for a in a_grid])
    ax.fill_between(a_grid, r_lo, r_hi, color="#cfe4ff", alpha=0.65, label="Lube 2005 A-B band (±15%)")
    a_low = a_grid[a_grid <= 1.8]
    a_high = a_grid[a_grid >= 2.8]
    ax.plot(a_low, 1.2 * a_low, "k-", lw=1.4, label="Series A: 1.2a / 1.9a^(2/3)")
    ax.plot(a_high, 1.9 * a_high ** (2.0 / 3.0), "k-", lw=1.4)
    ax.plot(a_low, 1.6 * a_low, "k--", lw=1.2, label="Series B: 1.6a / 2.2a^(2/3)")
    ax.plot(a_high, 2.2 * a_high ** (2.0 / 3.0), "k--", lw=1.2)
    for row in rows:
        a = float(row["aspect"])
        val = float(row["runout_n"])
        if row["expectation"] == "reject":
            ax.scatter([a], [val], marker="x", s=70, color="#6b7280", zorder=5, label="negctl (rejected)")
        else:
            ok = row["run_result"] == "PASS"
            ax.scatter([a], [val], marker="o", s=55, color="#15803d" if ok else "#dc2626", zorder=5)
    ax.set_xlabel("Aspect ratio a = H0 / L0")
    ax.set_ylabel("Dimensionless runout (L∞ - L0) / L0")
    ax.set_title("(a) Runout scaling (Lube 2005 Eqs. 3-4, Figs. 9-10)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, loc="upper left")

    # Panel (b): Dimensionless final height
    ax = axes[0, 1]
    h_lo = np.array([lube_height_band(a)[0] for a in a_grid])
    h_hi = np.array([lube_height_band(a)[1] for a in a_grid])
    ax.fill_between(a_grid, h_lo, h_hi, color="#d1fae5", alpha=0.65, label="Lube 2005 A-B band (±15%)")
    a_hlo = a_grid[a_grid <= 1.15]
    a_hhi = a_grid[a_grid >= 1.15]
    ax.plot(a_hlo, a_hlo, "k-", lw=1.4, label="Series A: a / 1.1a^(2/5)")
    ax.plot(a_hhi, 1.1 * a_hhi**0.4, "k-", lw=1.4)
    ax.plot(a_hhi, 1.0 * a_hhi**0.4, "k--", lw=1.2, label="Series B: 1.0a^(2/5)")
    for row in rows:
        a = float(row["aspect"])
        val = float(row["height_n"])
        if row["expectation"] == "reject":
            ax.scatter([a], [val], marker="x", s=70, color="#6b7280", zorder=5, label="negctl (rejected)")
        else:
            ok = row["run_result"] == "PASS"
            ax.scatter([a], [val], marker="o", s=55, color="#15803d" if ok else "#dc2626", zorder=5)
    ax.set_xlabel("Aspect ratio a = H0 / L0")
    ax.set_ylabel("Dimensionless final height H∞ / L0")
    ax.set_title("(b) Final height scaling (Lube 2005 Eqs. 6-7, Fig. 11)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, loc="upper left")

    # Panel (c): Collapse duration
    ax = axes[1, 0]
    t_lo = np.array([lube_duration_band(a)[0] for a in a_grid])
    t_hi = np.array([lube_duration_band(a)[1] for a in a_grid])
    ax.fill_between(a_grid, t_lo, t_hi, color="#fef3c7", alpha=0.75, label="Lube 2005 Eq. 17 (±25%)")
    ax.plot(a_grid, 3.3 * np.sqrt(a_grid), "k-", lw=1.5, label="Lube 2005: 3.3 a^(1/2)")
    for row in rows:
        if row["expectation"] == "reject":
            continue
        a = float(row["aspect"])
        val = float(row["t_inf_n"])
        ok = row["run_result"] == "PASS"
        ax.scatter([a], [val], marker="o", s=55, color="#15803d" if ok else "#dc2626", zorder=5)
    ax.set_xlabel("Aspect ratio a = H0 / L0")
    ax.set_ylabel("Dimensionless duration t∞ / √(L0/g)")
    ax.set_title("(c) Collapse duration (Lube 2005 Eq. 17, Fig. 15)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, loc="upper left")

    # Panel (d): Universal front kinematics D(T) for a >= 3 (Lube Fig. 16)
    ax = axes[1, 1]
    colors = {"a=3.0": "#2563eb", "a=5.0": "#ea580c", "a=7.0": "#7c3aed"}
    for lbl in ("a=3.0", "a=5.0", "a=7.0"):
        a, l0, toe, fh = histories[lbl]
        r_inf = float(fh["front_reach"][-1])
        dx_inf = max(r_inf - l0, 1e-6)
        # Shift front_reach by +0.5*dx (outer particle face) so D(0) = 0
        D = np.clip((fh["front_reach"] + 0.002 - l0) / (dx_inf + 0.002), 0.0, 1.05)
        T = fh["t_over_tref"]
        mask = T <= 1.25
        ax.plot(T[mask], D[mask], lw=1.8, color=colors[lbl], label=f"SPH {lbl}")
    ax.axhline(1.0, color="#6b7280", ls=":", lw=1.0)
    ax.axvline(1.0, color="#6b7280", ls=":", lw=1.0)
    ax.set_xlim(0.0, 1.25)
    ax.set_ylim(-0.02, 1.12)
    ax.set_xlabel("Normalized time T = t / [3.3 √(H0/g)]")
    ax.set_ylabel("Normalized front excursion D = (x_f - L0) / (L∞ - L0)")
    ax.set_title("(d) Front kinematics collapse for a > 2.8 (cf. Lube Fig. 16)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, loc="lower right")

    fig.savefig(PLOTS / "lube2005_scaling.png", dpi=170)
    plt.close(fig)

    # ── Figure 2: Transient h(x, t) profiles & self-similar final shapes ─────
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2), constrained_layout=True)

    snap_specs = [
        ("T0p00", "T = 0.00", "#111827", "--"),
        ("T0p30", "T = 0.30", "#2563eb", "-"),
        ("T0p50", "T = 0.50", "#0891b2", "-"),
        ("T0p75", "T = 0.75", "#d97706", "-"),
        ("T1p00", "T = 1.00", "#dc2626", "-"),
        ("final", "Final", "#15803d", "-"),
    ]

    for ax, lbl, title in (
        (axes[0, 0], "a=0.5", "(a) Transient h(x,t), a = 0.5 (cf. Lube Fig. 3a-d)"),
        (axes[0, 1], "a=1.5", "(b) Transient h(x,t), a = 1.5 (cf. Lube Fig. 3e-h)"),
        (axes[1, 0], "a=7.0", "(c) Transient h(x,t), a = 7.0 (cf. Lube Fig. 3i-l)"),
    ):
        a, l0, toe, h_max, _, _ = profiles[lbl]
        tp = transients[lbl]
        for key, disp, col, ls in snap_specs:
            if key not in tp:
                continue
            _, _, xs, hs = tp[key]
            xp, hp = sym_profile(xs, hs)
            ax.plot(xp / l0, hp / l0, color=col, ls=ls, lw=1.6, label=disp)
        if lbl == "a=7.0" and "t83ms" in tp:
            t83, _, xs83, hs83 = tp["t83ms"]
            xp83, hp83 = sym_profile(xs83, hs83)
            h_ff = (a * l0 - 0.5 * GRAVITY * t83 * t83) / l0
            ax.plot(xp83 / l0, hp83 / l0, color="#7c3aed", ls=":", lw=1.6, label=f"t={t83*1e3:.0f}ms")
            ax.axhline(h_ff, color="#7c3aed", ls="--", lw=1.0, alpha=0.7, label=f"free-fall h_f/L0={h_ff:.2f}")
        ax.set_xlabel("x / L0")
        ax.set_ylabel("h(x, t) / L0")
        ax.set_title(title)
        ax.set_xlim(0.0, max(toe / l0 * 1.15, 2.0))
        ax.set_ylim(0.0, a * 1.12)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=7.5, loc="upper right", ncol=2)

    # Panel (d): Normalized final deposit profiles h(x)/H_inf vs x/L_inf (Lube Fig. 12)
    ax = axes[1, 1]
    cmap = plt.get_cmap("viridis")
    phys_labels = [c[0] for c in CASES if c[3] == "accept"]
    for idx, lbl in enumerate(phys_labels):
        a, l0, toe, h_max, xs, hs = profiles[lbl]
        xp, hp = sym_profile(xs, hs)
        mask = xp <= toe * 1.02
        an_val = next(float(r["area_n"]) for r in rows if r["case"] == lbl)
        ls = "-" if a > 2.8 else "--"
        lw = 2.0 if a > 2.8 else 1.2
        ax.plot(
            xp[mask] / toe,
            hp[mask] / h_max,
            color=cmap(idx / max(len(phys_labels) - 1, 1)),
            ls=ls,
            lw=lw,
            label=f"{lbl} (A_n={an_val:.2f})",
        )
    ax.set_xlim(0.0, 1.02)
    ax.set_ylim(0.0, 1.05)
    ax.set_xlabel("Normalized distance x / L∞")
    ax.set_ylabel("Normalized height h(x) / H∞")
    ax.set_title("(d) Final self-similar profiles (Lube Fig. 12; A_n ≈ 0.37 for a>2.8)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.5, loc="upper right")

    fig.savefig(PLOTS / "lube2005_profiles.png", dpi=170)
    plt.close(fig)

    print(f"Wrote {csv_path}")
    print(f"Wrote {PLOTS / 'lube2005_scaling.png'}")
    print(f"Wrote {PLOTS / 'lube2005_profiles.png'}")

    resolution_study()


if __name__ == "__main__":
    import sys

    if "--resolution-only" in sys.argv[1:]:
        PLOTS.mkdir(exist_ok=True)
        resolution_study()
    else:
        main()
