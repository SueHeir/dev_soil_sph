"""Offline SPHERIC Test 2 mass replay; run with python3 -B test_mass.py.

Inputs: adjacent config_*.toml and data/sim_*.csv, plus six required
repository-root target/ traces (see MASS_DIAGNOSTIC.md). No calibration, fitted
parameters or independent holdout. The zero-g fixture is a negative control.
These are regression expectations for recorded failures, not validation.
No fine CSV or pre/post-exchange owner histories are supplied (see README.md).
"""

from collections import Counter
import csv
import math
from pathlib import Path
import tomllib
import unittest

HERE = Path(__file__).resolve().parent
HEADER = (
    "t_s,P1_Pa,P2_Pa,P3_Pa,P4_Pa,P5_Pa,P6_Pa,P7_Pa,P8_Pa,"
    "H1_m,H2_m,H3_m,H4_m,max_speed_ms,rho_min,rho_max,total_mass_kg"
).split(",")
LIMIT = 1e-6  # plot_results.py: BAND_MASS_DRIFT
ROUND_KG = 0.00005  # main.rs: write_csv prints four decimal places


def replay(rows, particle_kg, initial_count, dt, sample_dt, steps):
    """Check the full recorder grid and return (time_s, mass_kg, equivalents)."""
    if not all(math.isfinite(x) and x > 0 for x in (particle_kg, dt, sample_dt)):
        raise ValueError("invalid scale")
    if particle_kg <= 2 * ROUND_KG or sample_dt < dt or steps < 1 or initial_count < 1:
        raise ValueError("ambiguous mass or sampling grid")
    if next(rows, None) != HEADER:
        raise ValueError("unexpected sensor schema")
    samples = []
    for i, row in enumerate(rows):
        values = list(map(float, row))
        if len(values) != len(HEADER) or not all(map(math.isfinite, values)):
            raise ValueError(f"invalid sample {i}")
        t, kg = values[0], values[-1]
        if samples and t <= samples[-1][0]:
            raise ValueError(f"non-increasing time at sample {i}")
        # record_step takes the first integration step at or after each target.
        step = math.ceil((i * sample_dt - 1e-12) / dt)
        if step > steps or t != round(step * dt, 6):
            raise ValueError(f"off-grid time at sample {i}")
        if not math.isfinite(kg / particle_kg):
            raise ValueError(f"invalid mass scale at sample {i}")
        count = round(kg / particle_kg)
        if count <= 0 or abs(kg - count * particle_kg) > ROUND_KG:
            raise ValueError(f"inconsistent mass at sample {i}")
        if i == 0 and count != initial_count:
            raise ValueError("initial mass disagrees with insertion lattice")
        samples.append((t, kg, count))
    if len(samples) < 2 or len(samples) * sample_dt <= steps * dt + 1e-12:
        raise ValueError("incomplete trace")
    return samples


def load(case, count):
    with (HERE / f"config_{case}.toml").open("rb") as source:
        config = tomllib.load(source)
    bench = config["bench"]
    fluid, = config["sph"]["fluids"]
    column, = (x for x in config["sph"]["insert"] if not x.get("frozen", False))
    run, = config["run"]
    if column["material"] != fluid["name"] or "rest_density" in column:
        raise ValueError("unexpected fluid model")
    if config["gravity"] != dict(gx=0, gy=0, gz=0 if case == "negctl" else -9.81):
        raise ValueError("unexpected gravity")
    # crates/soil_sph_atom/src/insert.rs: reference kg/m³ times spacing³ (m³).
    axes = zip(column["region_min"], column["region_max"], strict=True)
    lattice = math.prod(max(1, math.floor((hi - lo) / column["spacing"] + 1e-6))
                        for lo, hi in axes)
    if lattice != count:
        raise ValueError(f"unexpected lattice size: {lattice}")
    particle_kg = fluid["rho_0"] * column["spacing"] ** 3
    with (HERE / "data" / Path(bench["output_csv"]).name).open(newline="") as source:
        return replay(csv.reader(source, strict=True), particle_kg, count,
                      run["dt"], bench["sample_dt"], run["steps"])


class MassRegression(unittest.TestCase):
    def test_archived_runs(self):
        with (HERE / "plots/spheric_test2_results.csv").open(newline="") as source:
            results = {row["case"]: row for row in csv.DictReader(source)}
        # Config, results key, initial equivalents, first changed sample, drops, deficit.
        cases = [
            ("coarse", "coarse_dx050", 5500, 0.3052, 221, 284),
            ("medium", "medium_dx037", 13770, 0.1101, 855, 1776),
            ("negctl", "negctl_zerog", 5500, None, 0, 0),
        ]
        for case, key, initial, onset, drops, deficit in cases:
            with self.subTest(case=case):
                samples = load(case, initial)
                m0 = samples[0][1]
                peak = max(abs(m - m0) for _, m, _ in samples) / m0
                final = abs(samples[-1][1] - m0) / m0
                changes = [(b[0], a[2] - b[2]) for a, b in zip(samples, samples[1:])
                           if a[2] != b[2]]
                first = changes[0][0] if changes else None
                self.assertEqual(first, onset)
                self.assertEqual(len(changes), drops)
                self.assertTrue(all(delta > 0 for _, delta in changes))
                self.assertEqual(initial - samples[-1][2], deficit)
                self.assertEqual(peak, final)
                self.assertEqual(peak, float(results[key]["mass_rel_drift"]))
                self.assertEqual(peak > LIMIT, "mass" in results[key]["failed_checks"].split(";"))
                self.assertEqual(peak <= LIMIT, case == "negctl")
                if case == "negctl":
                    self.assertEqual(peak, 0)
                print(f"{case}: samples={len(samples)} first_change_s={first} "
                      f"peak={peak:.3%} final={final:.3%} net_deficit_eq={deficit} "
                      f"mass={'FAIL' if peak > LIMIT else 'PASS'}")

    def test_apple_silicon_rank_trajectories(self):
        target = HERE.parents[1] / "target"
        for case in ("coarse", "negctl"):
            # Compare every layout to the same archived window, not just rank 1.
            expected = [(t, kg) for t, kg, _ in load(case, 5500) if t <= 0.6]
            for ranks in (1, 2, 4):
                with self.subTest(case=case, processors_x=ranks):
                    path = target / f"{case}-{ranks}.csv"
                    with path.open(newline="") as source:
                        samples = replay(csv.reader(source, strict=True),
                                         particle_kg=0.125, initial_count=5500,
                                         dt=0.0004, sample_dt=0.005, steps=1500)
                    trajectory = [(t, kg) for t, kg, _ in samples]
                    self.assertEqual(len(trajectory), 121)
                    self.assertEqual(trajectory, expected)
                    first = next((t for t, kg in trajectory if kg != 687.5), None)
                    if case == "coarse":
                        self.assertEqual(first, 0.3052)
                        self.assertEqual(trajectory[-1], (0.6, 685.25))
                    else:
                        self.assertIsNone(first)

    def test_synthetic_owner_census(self):
        # Two expected fluid IDs; census BEFORE applying the recorder's wall mask.
        # Entries are (tag, local, boundary flag, kg), not archived particle data.
        a = (1, True, 0, 0.125)
        b = (2, True, 0, 0.125)
        ghost = (2, False, 0, 0.125)
        wall = (2, True, 1, 0.125)
        expected = Counter([1, 2])

        def audit(*ranks):
            local = [entry for rank in ranks for entry in rank if entry[1]]
            owners = Counter(entry[0] for entry in local)
            kg = sum(m for _, _, flag, m in local if flag <= 0.5)
            return kg, dict(expected - owners), dict(owners - expected)

        # Same mass, different owner multiplicities (missing, excess).
        self.assertEqual(audit([a, b], [ghost]), (0.250, {}, {}))
        self.assertEqual(audit([a, ghost], [b]), (0.250, {}, {}))
        self.assertEqual(audit([a], [a]), (0.250, {2: 1}, {1: 1}))
        self.assertEqual(audit([a], []), (0.125, {2: 1}, {}))
        self.assertEqual(audit([a, ghost], []), (0.125, {2: 1}, {}))
        self.assertEqual(audit([a], [wall]), (0.125, {}, {}))
        self.assertEqual(audit([a], [(2, True, 0, 0.0625)]), (0.1875, {}, {}))

    def test_invalid_traces(self):
        def row(t, kg="0.2500"):
            return [str(t)] + ["0"] * 15 + [kg]

        valid = [HEADER, row(0), row(1), row(2)]

        def check(rows):
            return replay(iter(rows), 0.125, 2, 1, 1, 2)

        self.assertEqual(len(check(valid)), 3)
        corrupt = {
            "schema": [HEADER[::-1], *valid[1:]],
            "empty": [HEADER],
            "wrong initial": [HEADER, row(0, "0.1250"), *valid[2:]],
            "missing interior": [HEADER, row(0), row(2)],
            "truncated": valid[:-1],
            "extra": valid + [row(3)],
            "duplicate": valid[:-1] + [row(1)],
            "backward": valid[:-1] + [row(0.5)],
            "off grid": valid[:-1] + [row(1.9)],
            "short": valid[:-1] + [row(2)[:-1]],
            "wide": valid[:-1] + [row(2) + ["0"]],
            "bad sensor": valid[:-1] + [["2", "nan", *row(2)[2:]]],
        }
        for value in ("nan", "inf", "-inf", "bad"):
            corrupt["time " + value] = valid[:-1] + [row(value)]
        for value in ("nan", "inf", "-inf", "0", "-0.125", "0.1249", "1e308"):
            corrupt["mass " + value] = valid[:-1] + [row(2, value)]
        for name, rows in corrupt.items():
            with self.subTest(name=name), self.assertRaises(ValueError):
                check(rows)


if __name__ == "__main__":
    unittest.main()
