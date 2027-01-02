"""Broken benchmark runs must fail even if both drivers exit successfully."""
import io
import unittest
from contextlib import redirect_stdout
from unittest.mock import patch

from paired import compare

A = 'add,1,0,1.5,ff-{"INEXACT", "ROUNDED"}\n'
B = 'mul,2,2,2.5,abc\n'


class Paired(unittest.TestCase):
    def run_pair(self, runs):
        samples = io.StringIO()
        with patch("paired.subprocess.check_output", side_effect=runs), redirect_stdout(io.StringIO()):
            compare("mul", "base", "head", samples)
        return samples.getvalue().splitlines()

    def test_reordered(self):
        self.assertEqual(len(self.run_pair([A+B, B+A] * 20)), 41)

    def test_missing_or_changed(self):
        for runs in (["", ""], [A, B], [A+B, A], [A, A.replace("ff", "fe")],
                     [A+B, A+B, A, A]):
            with self.subTest(runs=runs), self.assertRaises(ValueError):
                self.run_pair(runs)

    def test_invalid(self):
        for row in [A+A, "x", "x,2,0,1,", " ,1,0,1,digest"] + [A.replace("1.5", v) for v in ["nan", "inf", "-1", "0"]]:
            with self.subTest(row=row), self.assertRaises(ValueError):
                self.run_pair([row, row])


if __name__ == "__main__":
    unittest.main()
