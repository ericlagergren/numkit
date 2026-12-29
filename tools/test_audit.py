"""The audit must reject disappeared, ignored and filtered-out checks."""
from pathlib import Path
import subprocess
import tempfile
import unittest

from audit import check_floors, counters, witnesses


class DisposableWorkspace(unittest.TestCase):
    def test_cargo_can_load_each_copy(self):
        import mutations
        import proof_kani

        for tool in (mutations, proof_kani):
            with self.subTest(tool=tool.__name__), tempfile.TemporaryDirectory() as tmp:
                tool.copy_workspace(Path(tmp))
                subprocess.run(["cargo", "metadata", "--locked", "--no-deps", "--format-version", "1"],
                               cwd=tmp, check=True, stdout=subprocess.DEVNULL)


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

    def test_file_missing_from_main(self):
        (self.root / "tests/group").mkdir()
        for name in ["main", "listed", "forgotten"]:
            (self.root / f"tests/group/{name}.rs").touch()
        lines = ("Running tests/two.rs (path)\ntest example ... ok\n"
                 "Running tests/group/main.rs (path)\ntest listed::example ... ok\n")
        with self.assertRaisesRegex(ValueError, "forgotten"):
            self.parse(lines)
        passed, _ = self.parse(lines + "test forgotten::example ... ok\n")
        self.assertIn("group/listed::example", passed)

    def test_ignored_is_separate(self):
        passed, ignored = self.parse("Running tests/two.rs (path)\ntest example ... ignored, oracle\n")
        self.assertEqual(passed, {"one/example"})
        self.assertEqual(ignored, {"two/example"})

    def test_optional_simd_timings(self):
        passed, ignored = self.parse(
            "Running tests/two.rs (path)\ntest example ... ok\n"
            "Running unittests crates/numkit/src/lib.rs (path)\n"
            "test simd::timings::batch_parse ... ignored, timing\n"
            "test interchange::products::paired ... ignored, native SIMD timing\n"
            "test interchange::neon::products::paired ... ignored, native SIMD timing\n"
            "test interchange::products::other ... ignored\n"
            "test simd::tests::vectors_match_lanes ... ignored\n")
        self.assertEqual(passed, {"one/example", "two/example"})
        self.assertEqual(ignored, {"lib/simd::tests::vectors_match_lanes", "lib/interchange::products::other"})

    def test_absent_counters(self):
        self.assertEqual(list(counters([0, 3, 0, 0, 5, 7])), [0, 3, "", "", 5, 7])
        with self.assertRaises(ValueError):
            list(counters([5, 4]))

    def test_branch_drops(self):
        for hit, count in [(0, 0), (1, 100)]:
            with self.assertRaisesRegex(ValueError, "bounded.*branches"):
                check_floors({"bounded": [100, 100, 100, 100, hit, count]}, branches=True)

    def test_coverage_drops(self):
        for measured in ([0, 0, 0, 0], [1, 100, 100, 100], [100, 100, 1, 100]):
            with self.assertRaisesRegex(ValueError, "bounded"):
                check_floors({"bounded": measured})


if __name__ == "__main__":
    unittest.main()
