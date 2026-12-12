"""Read-only SPHERIC 2 baseline diagnostic. No solver or plotter imports."""

import csv
import hashlib
import io
import json
import math
import sys
from bisect import bisect_left
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"
CASES = {"coarse_dx050": (6, 400), "medium_dx037": (6, 300), "negctl_zerog": (2, 400)}
REFERENCE = "2255b91e434a265825bf15d60f645a52d0d1ba3d2969d4b19b64a778437cf40f"
BASE = "t_s,P1_Pa,P2_Pa,P3_Pa,P4_Pa,P5_Pa,P6_Pa,P7_Pa,P8_Pa,H1_m,H2_m,H3_m,H4_m"
EXTRA = ",max_speed_ms,rho_min,rho_max,total_mass_kg"
DT = 0.005


def read_trace(path, case=None):
    data = path.read_bytes()
    digest = hashlib.sha256(data.replace(b"\r\n", b"\n")).hexdigest()
    lines = io.StringIO(data.decode("ascii"))
    header = lines.readline()
    while header.startswith("#"):
        header = lines.readline()
    expected = (BASE + (EXTRA if case else "")).split(",")
    if header.rstrip("\r\n").split(",") != expected:
        raise ValueError(f"{path.name}: missing or misordered columns")
    cols = {key: [] for key in expected}
    for i, row in enumerate(csv.reader(lines, strict=True)):
        values = list(map(float, row))
        if len(values) != len(expected) or not all(map(math.isfinite, values)):
            raise ValueError(f"{path.name}: invalid sample {i}")
        t = values[0]
        if i and t <= cols["t_s"][-1]:
            raise ValueError(f"{path.name}: unordered sample {i}")
        if case:
            step_us = CASES[case][1]
            target = ((i * 5000 + step_us - 1) // step_us) * step_us
            if t != target / 1_000_000:
                raise ValueError(f"{case}: off schedule at sample {i}")
            speed, low, high, mass = values[-4:]
            if speed < 0 or not 0 < low <= high or mass <= 0:
                raise ValueError(f"{case}: invalid health sample {i}")
        for key, value in zip(expected, values):
            cols[key].append(value)
    if case:
        if len(cols["t_s"]) != CASES[case][0] * 200 + 1:
            raise ValueError(f"{case}: incomplete or extra samples")
    elif digest != REFERENCE:
        raise ValueError("unexpected MARIN reference; check provenance")
    return cols, digest


def interpolate(trace, key, grid):
    times, values = trace["t_s"], trace[key]
    result = []
    for t in grid:
        j = bisect_left(times, t)
        if j == 0:
            result.append(values[0])
        elif j == len(times):
            raise ValueError("short trace")
        else:
            slope = (values[j] - values[j-1]) / (times[j] - times[j-1])
            result.append(values[j-1] + slope * (t - times[j-1]))
    if not all(map(math.isfinite, result)):
        raise ValueError("interpolation overflow")
    return result


def smooth(raw):
    padded = [0., 0., *raw, 0., 0.]
    return [math.fsum(padded[i:i+5]) / 5 for i in range(len(raw))]


def peak(signal):
    i = max(range(240), key=signal.__getitem__)
    return signal[i], i * DT if signal[i] > 0 else None


def arrival(raw):
    return next((i * DT for i, p in enumerate(raw) if p > 500), None)


def pressure(reference, simulation):
    if len(reference) != len(simulation) or len(reference) < 242:
        raise ValueError("incomplete pressure comparison")
    if not all(map(math.isfinite, reference)) or not all(map(math.isfinite, simulation)):
        raise ValueError("nonfinite pressure")
    ref, sim = smooth(reference), smooth(simulation)
    rp, rt = peak(ref)
    sp, st = peak(sim)
    if rp <= 0:
        raise ValueError("no positive reference peak")
    mse = math.fsum((x-y)**2 for x, y in zip(ref, sim)) / len(ref)
    return dict(nrmse=math.sqrt(mse) / 5395.5, rmse_Pa=math.sqrt(mse),
                ref_peak_Pa_s=(rp, rt), sim_peak_Pa_s=(sp, st),
                ref_raw_Pa_s=peak(reference), sim_raw_Pa_s=peak(simulation),
                peak_rel_err=abs(sp-rp)/rp, peak_dt_s=None if st is None else st-rt)


def evaluate(exp, sim, case):
    times = sim["t_s"]
    grid = [i * DT for i in range(len(times))]
    result = dict(case=case, samples=len(grid), end_s=times[-1],
                  max_grid_offset_s=max(abs(t-u) for t, u in zip(times, grid)))
    checks = {}
    for name in ("P1", "P3"):
        ref = interpolate(exp, name + "_Pa", grid)
        raw = interpolate(sim, name + "_Pa", grid)
        metrics = result[name] = pressure(ref, raw)
        checks[name + "_nrmse"] = metrics["nrmse"] <= 0.25
        if name == "P1":
            a, b = arrival(ref), arrival(raw)
            if a is None:
                raise ValueError("missing MARIN arrival")
            metrics.update(ref_arr_s=a, sim_arr_s=b, arr_err_s=None if b is None else abs(b-a))
            checks["P1_arr"] = b is not None and abs(b-a) <= 0.10
            checks["P1_peak"] = metrics["peak_rel_err"] <= 0.35

    roof = max(max(smooth(interpolate(sim, f"P{k}_Pa", grid))) for k in range(5, 9))
    result["roof_peak_Pa"] = roof
    front = result["P1"]["sim_peak_Pa_s"][0]
    checks["roof_lt_front"] = front > 0 and roof < front
    pressure_ok = all(checks.values())

    for key, choose in (("rho_min", min), ("rho_max", max)):
        idx = choose(range(len(times)), key=sim[key].__getitem__)
        result[key + "_kg_m3_s"] = sim[key][idx], times[idx]
    result["rho_max_ratio"] = max(sim["rho_max"]) / 1000
    checks["rho_bound"] = result["rho_max_ratio"] <= 1.05

    mass = sim["total_mass_kg"]
    drift = [abs(m-mass[0])/mass[0] for m in mass]
    first = next((t for t, d in zip(times, drift) if d > 1e-6), None)
    result.update(initial_kg=mass[0], final_kg=mass[-1], first_mass_failure_s=first,
                  max_mass_rel_drift=max(drift), max_drift_s=times[drift.index(max(drift))])
    checks["mass"] = max(drift) <= 1e-6
    for name in ("P1", "P3"):
        p, t = result[name]["sim_peak_Pa_s"]
        if p > 0:
            i = bisect_left(times, t)
            result[name]["drift_at_next_sample_rel_s"] = drift[i], times[i]
    result["failed"] = [k for k, ok in checks.items() if not ok]
    result["expected_rejection"] = case == "negctl_zerog"
    health_ok = checks["mass"] and checks["rho_bound"]
    expected_pressure_ok = not result["expected_rejection"]
    result["expectation_met"] = health_ok and pressure_ok == expected_pressure_ok
    return result


def audit():
    exp, digest = read_trace(DATA / "marin_exp_data.csv")
    records = []
    for case in CASES:
        sim, sha = read_trace(DATA / f"sim_{case}.csv", case)
        records.append(dict(evaluate(exp, sim, case), sha256_lf=sha))
    return dict(reference_sha256_lf=digest, cases=records)


if __name__ == "__main__":
    try:
        report = audit()
        print(json.dumps(report, indent=2, allow_nan=False))
    except (ValueError, OSError, ArithmeticError, csv.Error) as error:
        print(f"INVALID: {error}", file=sys.stderr)
        sys.exit(2)
    sys.exit(int(not all(r["expectation_met"] for r in report["cases"])))
