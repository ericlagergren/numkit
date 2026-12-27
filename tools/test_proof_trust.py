"""Negative controls for the Verus trust inventory. Run from the repo root."""
from pathlib import Path
import tempfile
import unittest

from proof_inventory import compare
from proof_trust import LAYOUT, exceptions, inventory


class Trust(unittest.TestCase):
    def test_verus(self):
        # Use the real compiler. The statement extends beyond the reported span.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "model.rs"
            statement = "pub(crate) axiom fn example(x: int)\n    ensures x == x;"
            expected = [(str(root), " ".join(statement.split()), "")]

            def check(source):
                root.write_text("use vstd::prelude::*;\nverus! {\n" + source + "\n}\n")
                compare("trust", expected, list(exceptions(root)))

            check(statement)
            with self.assertRaisesRegex(ValueError, "missing"):
                check(statement.replace("x == x", "false"))
            with self.assertRaisesRegex(ValueError, "extra or duplicate"):
                check(statement + "\npub(crate) axiom fn extra() ensures false;")
            with self.assertRaisesRegex(ValueError, "assume.*admit"):
                check(statement + "\nproof fn unsound() { assume(false); }")

    def test_dependencies(self):
        rows = Path("proofs/trust.txt").read_text().splitlines()
        kani = Path("proofs/kani.txt").read_text()
        verus = Path("proofs/verus.txt").read_text().splitlines()
        tests = LAYOUT.with_suffix("").joinpath("tests.rs").read_text()
        with self.assertRaisesRegex(ValueError, "Missing supporting check .*wrapped_words"):
            weakened = kani.replace("both limbs::steps::proofs::wrapped_words",
                                    "alloc limbs::steps::proofs::wrapped_words")
            list(inventory(rows, weakened.splitlines(), verus, tests))
        with self.assertRaisesRegex(ValueError, "Layout test calls"):
            list(inventory(rows, kani.splitlines(), verus, tests.replace("K96, 2", "K64, 1")))


if __name__ == "__main__":
    unittest.main()
