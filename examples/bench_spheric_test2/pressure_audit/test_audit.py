"""Offline baseline and fault-injection checks."""

import csv
import json
import subprocess
import sys
import unittest
from unittest.mock import Mock

import audit


class AuditTest(unittest.TestCase):
    def test_baseline_cli(self):
        run = subprocess.run([sys.executable, "-B", audit.__file__],
                             capture_output=True, text=True)
        self.assertEqual(run.returncode, 1, run.stderr)
        cases = json.loads(run.stdout)["cases"]
        self.assertEqual([c["case"] for c in cases],
                         ["coarse_dx050", "medium_dx037", "negctl_zerog"])
        self.assertEqual([c["expectation_met"] for c in cases], [False, False, True])
        for case in cases:
            self.assertIsInstance(case["failed"], list)
            self.assertRegex(case["sha256_lf"], r"^[0-9a-f]{64}$")

    def control(self, pressure_pass, faults=()):
        case = "negctl_zerog"
        sim, _ = audit.read_trace(audit.DATA / "sim_negctl_zerog.csv", case)
        grid = [i * audit.DT for i in range(len(sim["t_s"]))]
        pulse = [10000. if 75 <= i < 85 else 0. for i in range(len(grid))]
        exp = {"t_s": grid, "P1_Pa": pulse, "P3_Pa": pulse}
        if pressure_pass:
            sim.update(P1_Pa=pulse, P3_Pa=pulse)
        if "mass" in faults:
            sim["total_mass_kg"][-1] *= 1.01
        if "rho_bound" in faults:
            sim["rho_max"][-1] = 1051.
        return audit.evaluate(exp, sim, case)

    def test_control_pressure_pass_never_counts_as_rejection(self):
        for faults in ((), ("mass",), ("rho_bound",), ("mass", "rho_bound")):
            with self.subTest(faults=faults):
                result = self.control(True, faults)
                self.assertEqual(set(result["failed"]), set(faults))
                self.assertFalse(result["expectation_met"])

    def test_control_pressure_failure_requires_both_health_checks(self):
        healthy = self.control(False)
        self.assertIn("P1_arr", healthy["failed"])
        self.assertTrue(healthy["expectation_met"])
        for faults in (("mass",), ("rho_bound",), ("mass", "rho_bound")):
            with self.subTest(faults=faults):
                result = self.control(False, faults)
                self.assertEqual(set(result["failed"]), set(healthy["failed"]).union(faults))
                self.assertFalse(result["expectation_met"])

    def test_saved_results(self):
        path = audit.DATA.parent / "plots/spheric_test2_results.csv"
        with path.open(newline="") as file:
            saved = {row["case"]: row for row in csv.DictReader(file)}
        for result in audit.audit()["cases"]:
            oracle = saved[result["case"]]
            for sensor in ("P1", "P3"):
                p = result[sensor]
                for name, value in (("peak_20ms_Pa", p["sim_peak_Pa_s"][0]),
                                    ("peak_rel_err", p["peak_rel_err"]),
                                    ("nrmse", p["nrmse"])):
                    self.assertAlmostEqual(value, float(oracle[sensor + "_" + name]))
            self.assertAlmostEqual(result["rho_max_ratio"], float(oracle["rho_max_ratio"]))
            self.assertAlmostEqual(result["max_mass_rel_drift"], float(oracle["mass_rel_drift"]))
            failed = {s for s in oracle["failed_checks"].split(";") if not s.startswith("H")}
            self.assertEqual(set(result["failed"]), failed)
            self.assertAlmostEqual(result["P1"]["ref_arr_s"], 0.395)
            if result["case"] == "negctl_zerog":
                self.assertTrue(result["expectation_met"])
                self.assertIsNone(result["P1"]["sim_arr_s"])
                self.assertEqual(result["P1"]["sim_peak_Pa_s"], (0, None))
                self.assertIsNone(result["first_mass_failure_s"])
            else:
                self.assertFalse(result["expectation_met"])
                self.assertEqual(failed, {"P1_peak", "P1_nrmse", "P3_nrmse",
                                          "roof_lt_front", "mass", "rho_bound"})
                self.assertEqual(result["P1"]["sim_arr_s"], float(oracle["P1_arr_s"]))
                self.assertLess(result["first_mass_failure_s"], result["P1"]["sim_arr_s"])

    def test_shift_not_aligned_away(self):
        signal = [0.] * 300
        signal[60:65] = [10000.] * 5
        shifted = [0.] * 30 + signal[:-30]
        self.assertEqual(audit.pressure(signal, signal)["nrmse"], 0)
        metrics = audit.pressure(signal, shifted)
        self.assertGreater(metrics["nrmse"], 0.25)
        self.assertAlmostEqual(metrics["peak_dt_s"], 0.15)
        self.assertAlmostEqual(audit.arrival(shifted) - audit.arrival(signal), 0.15)

    def test_window_and_padding(self):
        signal = [0.] * 245
        signal[239:241] = [1., 100.]
        self.assertEqual(audit.peak(signal), (1., 1.195))
        self.assertEqual(audit.smooth(signal)[239], 20.2)
        self.assertEqual(audit.smooth([1.] * 5), [0.6, 0.8, 1., 0.8, 0.6])
        self.assertIsNone(audit.arrival([500.]))

    def test_invalid_control_cannot_count_as_rejection(self):
        rows = (audit.DATA / "sim_negctl_zerog.csv").read_bytes().splitlines()
        path = Mock()
        for index, value in ((0, b"0.005201"), (0, b"0"), (1, b"nan"), (3, b""),
                             (3, b"inf"), (14, b"1001"), (15, b"-inf"), (16, b"0"),
                             (14, b""), (15, b""), (16, b""), (16, b"nan")):
            fields = rows[2].split(b",")
            fields[index] = value
            path.read_bytes.return_value = b"\n".join(rows[:2] + [b",".join(fields)] + rows[3:])
            with self.subTest(index=index, value=value), self.assertRaises(ValueError):
                audit.read_trace(path, "negctl_zerog")
        for bad in (rows[:-1], rows[:5] + rows[6:],
                    [rows[0].replace(b"P3_Pa", b"P1_Pa")] + rows[1:]):
            path.read_bytes.return_value = b"\n".join(bad)
            with self.assertRaises(ValueError):
                audit.read_trace(path, "negctl_zerog")

    def test_invalid_reference_and_pressure(self):
        path = Mock()
        path.read_bytes.return_value = (audit.DATA / "marin_exp_data.csv").read_bytes().replace(
            b"-45.93", b"-45.94", 1)
        with self.assertRaises(ValueError):
            audit.read_trace(path)
        for bad in ([], [0.] * 300, [float("nan")] * 300):
            with self.assertRaises(ValueError):
                audit.pressure(bad, [1.] * 300)


if __name__ == "__main__":
    unittest.main()
