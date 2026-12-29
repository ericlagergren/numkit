"""Negative controls for the pinned discrepancy register."""
import copy
import decimal as d
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import stress


class Review(unittest.TestCase):
    def setUp(self):
        self.case = ["f1296", 1, 96, -95, "down", 1, ["9E0", "0.5"],
                     ["2", ["Inexact", "Rounded"]], ["3", ["INEXACT", "ROUNDED"]],
                     ["2", ["INEXACT", "ROUNDED"]], "value", "decNumber"]

    def test_majority_does_not_decide(self):
        self.assertEqual(stress.review({"power": [self.case]})[0][-1], "half-power")
        for value in ["2", "3.0", "-3"]:
            broken = copy.deepcopy(self.case)
            broken[8][0] = value
            with self.assertRaisesRegex(ValueError, "expected"):
                stress.review({"power": [broken]})

    def test_independent_rounding(self):
        for op, args, expected in (
            ("exp", ["1"], "2.718282"),
            ("ln", ["2"], "0.6931472"),
            ("log10", ["2"], "0.3010300"),
            ("power", ["-3", "-9"], "-0.00005080526"),
        ):
            with self.subTest(op=op):
                _, out = stress.decide(op, d.Context(prec=7), list(map(d.Decimal, args)))
                self.assertEqual(out, [expected, ["INEXACT", "ROUNDED"]])

    def test_flags_and_scope(self):
        self.case[8][1].pop()
        with self.assertRaisesRegex(ValueError, "expected"):
            stress.review({"power": [self.case]})
        with self.assertRaisesRegex(ValueError, "unresolved"):
            stress.review({"unreviewed": [self.case]})

    def test_diagnostics_must_be_complete(self):
        script = Path(__file__).with_name("triage.py")
        case = "f1296 power 9E0 0.5 -> 2 Inexact Rounded"
        diagnostic = case + ' | 3 {"INEXACT", "ROUNDED"} [p=1, Down]\n'
        summary = 'Ran 1 in 1 files, failed {"power": 1}\n'
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / "cases"
            source.write_text("precision: 1\nmaxexponent: 96\nminexponent: -95\n"
                              f"rounding: down\nclamp: 1\n{case}\n")
            log = Path(tmp) / "log"
            for text, reason in [
                (summary, "incomplete failure log"),
                (diagnostic, "missing decTest completion marker"),
                (diagnostic * 2 + summary, "duplicate failure"),
                (diagnostic + summary * 2, "duplicate decTest completion marker"),
                (diagnostic + summary.replace("power", "add"), "incomplete failure diagnostics"),
            ]:
                log.write_text(text)
                proc = subprocess.run([sys.executable, script, source, log], capture_output=True, text=True)
                self.assertEqual(proc.returncode, 1)
                self.assertIn(reason, proc.stderr)

    def test_changed_cases(self):
        records = {"power": [self.case]}
        with tempfile.TemporaryDirectory() as tmp, patch.object(stress, "REGISTER", Path(tmp) / "old"):
            stress.REGISTER.write_text(stress.render(stress.review(records)))
            self.case[7][0] = "4"
            with self.assertRaisesRegex(ValueError, "changed stress"), patch("builtins.print"):
                stress.check(records, tmp + "/new")
        with self.assertRaisesRegex(ValueError, "empty or duplicate"):
            stress.review({})
        with self.assertRaisesRegex(ValueError, "empty or duplicate"):
            stress.review({"power": [self.case, self.case]})


if __name__ == "__main__":
    unittest.main()
