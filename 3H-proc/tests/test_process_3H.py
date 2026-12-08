#!/usr/bin/env python3
"""Regression test: TR287 must reproduce the results of TR287_FINAL.xls.

Run with:  python3 -m unittest discover tests
"""
import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = ("TR287.zip", "TR287_decisions.json", "TR287_expected.csv")
HAVE_DATA = all((HERE / name).exists() for name in DATA)


def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter=";"))


@unittest.skipUnless(HAVE_DATA, "TR287 reference data not present (not published)")
class TestTR287(unittest.TestCase):
    def test_replay_matches_excel(self):
        self.check(["--replay", str(HERE / "TR287_decisions.json")], "")

    def test_interactive_matches_excel(self):
        answers = [
            "6", "bad calibration", "",           # 1. ignore step 6
            "1", "1",                             # 2. limits of the sheet
            # blanks above the limits: 3, 5, 29, 31, 33, 41, 43 -> "u"
            *["u", ""] * 7,
            "20", "u", "", "",                    # one more blank by hand
            "",                                   # 3. calibrations
            "1",                                  # 4. excess He limit
            "a", "y", "",                         # step 2: air ratio
            "", "w",
        ]
        # the Excel sheet used another 3He standard amount than the raw files
        self.check(["--std-he3", "1.659717895e-13"], "\n".join(answers) + "\n")

    def check(self, options, stdin):
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run(
                [sys.executable, "-B", str(HERE.parent / "process_3H.py"),
                 str(HERE / "TR287.zip"), "--outdir", tmp, *options],
                input=stdin, text=True, check=True, capture_output=True)
            got = {r["step"]: r for r in read(Path(tmp) / "TR287_details.csv")}
            ngdb = read(Path(tmp) / "NGDB_287.csv")
            logs = list(Path(tmp).glob("TR287_log_*.txt"))
            self.assertEqual(len(logs), 1)
            log = logs[0].read_text(encoding="utf-8")
            for part in ("PROCESSING RECORD", "SAMPLES", "DATABASE FILE"):
                self.assertIn(part, log)
        expected = read(HERE / "TR287_expected.csv")
        self.assertEqual([r["lab_code_tri"] for r in ngdb],
                         [r["lab_code"] for r in expected])
        for e in expected:
            g = got[e["step"]]
            self.assertEqual(g["method"], e["method"], e["lab_code"])
            for key in ("tri", "e_tri"):
                self.assertAlmostEqual(float(g[key]) / float(e[key]), 1, places=9,
                                       msg=f"{e['lab_code']} {key}")


class TestBlankMethod(unittest.TestCase):
    """The decision tree of column AF."""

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


if __name__ == "__main__":
    unittest.main()
