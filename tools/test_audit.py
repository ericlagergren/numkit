"""The audit must reject disappeared, ignored and filtered-out checks."""
from pathlib import Path
import tempfile
import unittest

from audit import check_floors, witnesses


class Audit(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        (self.root / "tests").mkdir()
        for target in ["one", "two"]:
            (self.root / f"tests/{target}.rs").touch()
        self.log = self.root / "run.log"

    def parse(self, second):
        self.log.write_text("     Running tests/one.rs (path)\n"
                            "test example ... ok\n" + second)
        return witnesses(self.log, self.root)

    def test_target_disappears(self):
        for lines in ["", "Running tests/two.rs (path)\nrunning 0 tests\n",
                      "Running tests/two.rs (path)\ntest example ... FAILED\n"]:
            with self.assertRaises(ValueError):
                self.parse(lines)

    def test_ignored_is_separate(self):
        passed, ignored = self.parse("Running tests/two.rs (path)\ntest example ... ignored, oracle\n")
        self.assertEqual(passed, {"one/example"})
        self.assertEqual(ignored, {"two/example"})

    def test_optional_parser_timing(self):
        passed, ignored = self.parse(
            "Running tests/two.rs (path)\ntest example ... ok\n"
            "Running unittests crates/numkit/src/lib.rs (path)\n"
            "test simd::timings::batch_parse ... ignored, timing\n"
            "test simd::tests::vectors_match_lanes ... ignored\n")
        self.assertEqual(passed, {"one/example", "two/example"})
        self.assertEqual(ignored, {"lib/simd::tests::vectors_match_lanes"})

    def test_coverage_drops(self):
        for measured in ([0, 0, 0, 0], [1, 100, 100, 100], [100, 100, 1, 100]):
            with self.assertRaisesRegex(ValueError, "bounded"):
                check_floors({"bounded": measured})


if __name__ == "__main__":
    unittest.main()
