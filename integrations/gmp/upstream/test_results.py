"""Exercise GNU suite accounting without building the upstream packages."""

import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


class Results(unittest.TestCase):
    def test_require_arithmetic_in_each_suite(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            logs = root / "logs"
            (logs / "events").mkdir(parents=True)
            for package in ("gmp", "mpfr"):
                for run in ("ref", "check"):
                    (logs / f"{package}-{run}").write_text("PASS: t-add\n")
                tests = root / package / "tests"
                tests.mkdir(parents=True)
                (tests / "t-add.trs").write_text(":test-result: PASS\n")
                (tests / "t-add.log").write_text("PASS t-add (exit status: 0)\n")

            def report():
                return subprocess.run(
                    [sys.executable, Path(__file__).with_name("results.py"), root],
                    capture_output=True, text=True,
                )

            # Normalization alone and traces from unrelated programs do not count.
            events = logs / "events" / "gmp_tests-t-add"
            events.write_text("gmp.reduce\n")
            decimal = logs / "decimal.txt"
            decimal.write_text("/usr/bin/cc\n")
            empty = report()
            self.assertNotEqual(empty.returncode, 0)
            self.assertIn("gmp", empty.stderr)
            self.assertIn("mpfr", empty.stderr)
            events.write_text("gmp.integer\n")
            partial = report()
            self.assertNotEqual(partial.returncode, 0)
            self.assertIn("mpfr", partial.stderr)
            decimal.write_text(f"{root}/mpfr/tests/t-add\n")
            full = report()
            self.assertEqual(full.returncode, 0, full.stderr)


if __name__ == "__main__":
    unittest.main()
