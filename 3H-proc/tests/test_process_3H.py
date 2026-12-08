#!/usr/bin/env python3
"""Tests for process_3H.py.

Run with:  python3 -m unittest discover tests

The TR287 tests need reference data, which are kept outside the repository. They are
looked for in the folder given by the environment variable NGPROC_TESTDATA, or else
in NGprocessing_testdata/3H-proc next to the repository folder.
"""
import csv
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = ("TR287", "TR287_decisions.json", "TR287_expected.csv")
TESTDATA = Path(os.environ.get(
    "NGPROC_TESTDATA", HERE.parents[2] / "NGprocessing_testdata" / "3H-proc"))
HAVE_DATA = all((TESTDATA / name).exists() for name in DATA)


def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter=";"))


@unittest.skipUnless(HAVE_DATA, "TR287 reference data not found (kept outside the repository)")
class TestTR287(unittest.TestCase):
    def test_replay_matches_reference(self):
        """The decisions file holds the 3He standard amount used for the reference."""
        got, ngdb = self.run_tool(["--replay", str(TESTDATA / "TR287_decisions.json")])
        expected = read(TESTDATA / "TR287_expected.csv")
        self.assertEqual([r["lab_code_tri"] for r in ngdb],
                         [r["lab_code"] for r in expected])
        for e in expected:
            g = got[e["step"]]
            self.assertEqual(g["method"], e["method"], e["lab_code"])
            # the reference used a depletion factor differing in the 9th digit
            for key in ("tri", "e_tri"):
                self.assertAlmostEqual(float(g[key]) / float(e[key]), 1, places=5,
                                       msg=f"{e['lab_code']} {key}")

    def test_interactive_matches_replay(self):
        """Entering the TR287 decisions by hand, with the standard of the raw files."""
        answers = [
            "1.5", "y", "1e-14", "y",             # 2. limits as for the reference
            # blanks above the limits: 3, 5, 29, 31, 33, 41, 43 -> "u"
            *["u", ""] * 7,
            "20", "u", "", "",                    # one more blank by hand
            "6", "i", "bad calibration", "",      # 3. ignore calibration step 6
            "2", "a", "y", "",                    # 4. step 2: air ratio, confirmed
            "", "w",
        ]
        entered, _ = self.run_tool([], "\n".join(answers) + "\n")

        dec = json.loads((TESTDATA / "TR287_decisions.json").read_text())
        dec["standard"]["he3"] = 1.627661e-13     # value in the TR287 raw files
        dec["ratios"]["2"]["ratio"] = None
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "decisions.json"
            path.write_text(json.dumps(dec))
            replayed, _ = self.run_tool(["--replay", str(path)])
        for step, r in replayed.items():
            self.assertEqual(entered[step]["tri"], r["tri"], step)

    def run_tool(self, options, stdin=""):
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run(
                [sys.executable, "-B", str(HERE.parent / "process_3H.py"),
                 str(TESTDATA / "TR287"), "--outdir", tmp, *options],
                input=stdin, text=True, check=True, capture_output=True)
            got = {r["step"]: r for r in read(Path(tmp) / "TR287_details.csv")}
            ngdb = read(Path(tmp) / "NGDB_287.csv")
            logs = list(Path(tmp).glob("TR287_log_*.txt"))
            self.assertEqual(len(logs), 1)
            log = logs[0].read_text(encoding="utf-8")
            for part in ("PROCESSING RECORD", "SAMPLES", "DATABASE FILE"):
                self.assertIn(part, log)
        return got, ngdb


class TestBlankMethod(unittest.TestCase):
    """The choice of the blank correction method."""

    def test_all_cases(self):
        sys.path.insert(0, str(HERE.parent))
        from process_3H import Meas, choose_method

        def row(typ, flag=""):
            return Meas("", 0, typ, "", 0, 0, 0, 0, 0, flag=flag)

        S = row("S")
        for following, method in (
                ([], "S-mB"), ([row("C")], "S-mB"),
                ([row("B")], "S-B1"),
                ([row("B", "x")], "S-mB"), ([row("B", "m")], "S-mB"),
                ([row("B", "u")], "S+B1-2mB"),
                ([row("B", "u"), row("S")], "S+B1-2mB"),
                ([row("B", "u"), row("B", "x")], "S+B1-2mB"),
                ([row("B", "u"), row("B", "m")], "S+B1-2mB"),
                ([row("B", "u"), row("B", "u")], "S+B1+B2-3mB"),
                ([row("B", "u"), row("B")], "S+B1-2B2")):
            self.assertEqual(choose_method([S, *following], 0), method)


class TestHeCorrection(unittest.TestCase):
    def test_ratio_uncertainty_is_propagated(self):
        sys.path.insert(0, str(HERE.parent))
        from process_3H import AIR_RATIO, Meas, residual_he_correction

        s = Meas("", 0, "S", "", 0, 0, 0, 0, 0)
        s.q_he3, s.e_q_he3, s.q_he4, s.e_q_he4 = 1e-14, 3e-16, 2e-9, 0.0
        residual_he_correction(s)
        self.assertAlmostEqual(s.tri / (1e-14 - AIR_RATIO * 2e-9), 1)
        self.assertAlmostEqual(s.e_tri / 3e-16, 1)
        s.ratio, s.e_ratio = 1e-7, 2e-7
        residual_he_correction(s)
        self.assertAlmostEqual(s.tri / (1e-14 - 2e-16), 1)
        self.assertAlmostEqual(s.e_tri / 5e-16, 1)       # 3e-16 and 4e-16 combined
        s.q_he4 = -1e-11
        residual_he_correction(s)
        self.assertEqual((s.tri, s.e_tri), (1e-14, 3e-16))


class TestBlankBar(unittest.TestCase):
    def test_scaling_and_cut_off(self):
        sys.path.insert(0, str(HERE.parent))
        from process_3H import blank_bar

        values = [0.4, 0.5, 0.6, 0.8]
        self.assertEqual(blank_bar(0.8, values), "#" * 20)
        self.assertEqual(blank_bar(0.4, values), "#" * 10)
        self.assertEqual(blank_bar(-0.1, values), "")
        extreme = values + [15.0]
        self.assertEqual(blank_bar(15.0, extreme), "#" * 19 + ">")
        self.assertEqual(blank_bar(0.5, extreme), "#" * 5)   # 1 without cut-off


if __name__ == "__main__":
    unittest.main()
