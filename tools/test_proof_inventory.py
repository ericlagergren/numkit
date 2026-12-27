"""Negative controls for the proof reports. Run with pinned Lean on PATH."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import proof_kani


class Inventory(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.proofs = Path(tmp.name) / "proofs"
        self.proofs.mkdir()

    def check(self, suite, error=None, *args):
        runner = Path(__file__).with_name("proof_inventory.py").resolve()
        result = subprocess.run([sys.executable, runner, suite, *args], cwd=self.proofs.parent,
                                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if error is None:
            self.assertEqual(result.returncode, 0, result.stdout)
        else:
            self.assertNotEqual(result.returncode, 0, result.stdout)
            self.assertIn(error, result.stdout)

    def test_lean(self):
        (self.proofs / "lean.txt").write_text("Model.lean Model step\n")
        path = self.proofs / "Model.lean"
        path.write_text("import Std\ntheorem Model.step : True := trivial\n")
        self.check("lean")
        path.write_text("import Std\naxiom Model.step : True\n")
        self.check("lean", "unreviewed axiom Model.step")
        path.write_text("import Std\n")
        self.check("lean", "Model.step")

    def test_z3(self):
        (self.proofs / "z3.txt").write_text("[model.py]\ncarry\nborrow\n")
        path = self.proofs / "model.py"
        path.write_text("print('PASS carry')\nprint('PASS borrow')\n")
        self.check("z3")
        path.write_text("print('PASS carry')\n" * 2)
        self.check("z3", "missing ['borrow'], extra or duplicate ['carry']")
        path.write_text("")
        self.check("z3", "missing ['carry', 'borrow']")
        path.unlink()
        self.check("z3", "missing ['model.py']")

    def test_removal(self):
        def git(*args):
            return subprocess.check_output(["git", *args], cwd=self.proofs.parent, text=True).strip()

        git("init", "-q")
        index = self.proofs / "lean.txt"
        index.write_text("Model.lean Model step\n")
        git("add", "proofs")
        base = git("write-tree")
        self.check("preserve", None, "--base", base)
        index.write_text("Model.lean Model unrelated\n")
        self.check("preserve", "removed reviewed checks ['Model.step']", "--base", base)

    def test_kani(self):
        name = proof_kani.PREFIX + "add"
        harness = {
            "name": name, "crate_name": "numkit", "resolved_unwind": None,
            "attributes": {"should_panic": False, "stubs": [], "verified_stubs": []},
            "outcome": {"kind": "COMPLETED", "verdict": "SUCCESS"},
            "checks": {"total": 1, "success": 1, "unreachable": []},
            "covers": {"total": 5, "satisfied": list(range(5))},
        }
        checks = ("overflow", "memory_safety", "unwinding", "assertion_reach_checks", "undefined_function")
        report = {"run_state": "COMPLETE", "outcome": {"kind": "COMPLETED"},
                  "configuration": {"checks": dict.fromkeys(checks, True)}, "harnesses": [harness]}
        expected = {name: None}
        proof_kani.validate(report, expected)
        harness["checks"]["unreachable"] = [name + ".panic.1"]
        with self.assertRaisesRegex(ValueError, "unreachable"):
            proof_kani.validate(report, expected)
        harness["checks"]["unreachable"] = []
        harness["covers"]["satisfied"].pop()
        with self.assertRaisesRegex(ValueError, "unsatisfied covers"):
            proof_kani.validate(report, expected)
        harness["covers"]["total"] = 4
        with self.assertRaisesRegex(ValueError, "missing"):
            proof_kani.validate(report, expected)
        report["harnesses"] = []
        with self.assertRaisesRegex(ValueError, "missing"):
            proof_kani.validate(report, expected)


if __name__ == "__main__":
    unittest.main()
