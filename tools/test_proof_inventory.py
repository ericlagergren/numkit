"""Negative controls for the proof reports. Use pinned Lean and Z3."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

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

    def test_radix_model_faults(self):
        script = Path(__file__).resolve().parents[1] / "proofs/radix_engine.py"
        source = script.read_text()
        faults = [
            ("bias+(y+c)", "bias+(y|c)", "biased carry and residue"),
            ("z.ULE(c,1)", "c==0", "radix input domain"),
            ("total == wide(x)+wide(y)+wide(c)", "True", "biased carry and residue unique"),
        ]
        for original, replacement, claim in faults:
            with self.subTest(claim=claim):
                self.assertEqual(source.count(original), 1)
                result = subprocess.run([sys.executable, "-"], text=True, capture_output=True,
                                        input=source.replace(original, replacement))
                self.assertEqual(result.returncode, 1)
                self.assertIn(f"ValueError: {claim} counterexample ", result.stderr)

    def test_removal(self):
        def git(*args):
            return subprocess.check_output(["git", *args], cwd=self.proofs.parent, text=True).strip()

        git("init", "-q")
        index = self.proofs / "lean.txt"
        index.write_text("Model.lean Model step\n")
        model = self.proofs / "Model.lean"
        model.write_text("theorem Model.step (n : Nat) : n + 0 = n := rfl\n")
        git("add", "proofs")
        base = git("write-tree")
        self.check("preserve", None, "--base", base)
        model.write_text("theorem Model.step (n : Nat) : n + 0 = n := by simp\n")
        self.check("preserve", None, "--base", base)
        model.write_text("theorem Model.step : True := trivial\n")
        self.check("preserve", "changed reviewed type for Model.step", "--base", base)
        index.write_text("Model.lean Model unrelated\n")
        self.check("preserve", "removed reviewed checks ['Model.step']", "--base", base)

    def test_replay(self):
        # Change both the statement and its comparison harness. The old
        # arithmetic checks must run against the old predicates, followed
        # by the old implications against the proposed predicates.
        root = self.proofs.parent
        contract = root / proof_kani.CONTRACT
        contract.parent.mkdir(parents=True)
        harness = contract.with_name("proofs.rs")
        contract.write_bytes(b"candidate")
        harness.write_bytes(b"edited")
        runs = []

        def record(path, alloc, selected):
            runs.append((harness.read_bytes(), contract.read_bytes(), set(selected)))

        prefix = proof_kani.PREFIX
        with patch.object(subprocess, "check_output", side_effect=[
            str(proof_kani.CONTRACT), b"reviewed", b"original",
        ]), patch.object(proof_kani, "verify", record):
            proof_kani.replay(root, "base")
        self.assertEqual(runs, [
            (b"original", b"reviewed", {prefix + "add", prefix + "sub"}),
            (b"original", b"candidate", {prefix + n for n in (
                "add", "sub", "domain", "sum_contract", "difference_contract")}),
        ])
        self.assertEqual(contract.with_name("baseline.rs").read_bytes(), b"reviewed")
        self.assertEqual(contract.read_bytes(), b"candidate")
        self.assertEqual(harness.read_bytes(), b"edited")

    def test_new_kani_controls(self):
        current = set(proof_kani.inventory(True))
        proof_kani.require_controls(current - {"proofs::fixed64_checked_add"})
        with self.assertRaisesRegex(ValueError, "covers and a mutation"):
            proof_kani.require_controls(current - {"proofs::add_sub_32"})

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
        expected = {name: (None, 5)}
        proof_kani.validate(report, expected)
        harness["checks"]["unreachable"] = [name + ".panic.1"]
        with self.assertRaisesRegex(ValueError, "unexpected checks"):
            proof_kani.validate(report, expected)
        harness["checks"]["success"] = 0
        with self.assertRaisesRegex(ValueError, "unreachable"):
            proof_kani.validate(report, expected)
        harness["checks"]["unreachable"] = []
        harness["checks"]["success"] = 1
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
