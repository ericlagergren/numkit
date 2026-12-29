"""Test the tests. Inject one fault at a time in a disposable copy of numkit."""
from pathlib import Path
import os
import shutil
import subprocess
import sys
import tempfile

# Fault, source, original, replacement, integration test (or lib), exact test name.
SQUARE = "self.checked_mul_to(rhs, r)"
ROW = "Err(error) => return Err(BatchError::Row { index, error }),"
EXP = "src/math/certified_exp.rs"
STEPS = "math::certified_exp::tests::outward_steps"
MUTATIONS = [
    ("drop reduction tail", EXP, "if lost || r != Small(0) {",
     "if !lost && r != Small(0) {", "lib", STEPS),
    ("truncate series enclosure", EXP, "hi.add(&Small(2))", "hi.add(&Small(1))", "lib", STEPS),
    ("round upper square inward", EXP, "if up && lost {", "if !up && lost {", "lib", STEPS),
    ("accept unresolved endpoints", EXP, "&& a.total_cmp(&b).is_eq()",
     "&& (a.total_cmp(&b).is_eq() || w == limit)", "lib",
     "math::certified_exp::tests::refine_or_signal_exhaustion"),
    ("empty fixture", "tests/gaussian.txt", None, "", "gaussian", "reference_values"),
    ("repeated input", "tests/gamma.txt", "-100.625 ", "-12.5 ", "gamma", "reference_values"),
    ("missing Dpd64", "tests/dectest.rs", 'let row = counts.entry((stringify!($t), case.op.clone()))',
     'let row = counts.entry((if stringify!($t) == "Dpd64" { "omitted" } else { stringify!($t) }, case.op.clone()))',
     "dectest", "native_words"),
    ("reverse tiny exp_m1 correction", "src/math/extended.rs",
     "if self.negligible(&x, 2) {\n            return self.near(&x, false);",
     "if self.negligible(&x, 2) {\n            return self.near(&x, true);",
     "fast_elementary", "tiny_functions_on_both_sides_of_a_midpoint"),
    ("lost sticky digit", "src/midpoint.rs", "if tail && matches!(half, Ordering::Equal)",
     "if !tail && matches!(half, Ordering::Equal)", "lib", "midpoint::tests::sticky_digit_decides_an_exact_tie"),
    ("ties to odd", "src/midpoint.rs", "last % 2 == 1", "last % 2 == 0", "contracts", "signed_division_grid"),
    ("batch parity", "src/batch/blocks.rs", "as u64 * (q & 1)", "as u64 * ((q + 1) & 1)",
     "contracts", "batch_rounds_signed_ties_in_every_lane"),
    ("lost Inexact", "src/decimal/context.rs", "self.flags |= Status::INEXACT;",
     "self.flags |= Status::EMPTY;", "dectest", "directives_and_exact_conditions"),
    ("wrong endian", "src/fixed/cbor.rs", "arg.to_be_bytes().get", "arg.to_le_bytes().get",
     "cbor", "preferred_widths_and_nonpreferred_input"),
    ("write after failure", "src/batch.rs", ROW,
     "Err(error) => { if let Some(next) = rest.first_mut() { *next = *slot; } return Err(BatchError::Row { index, error }) },",
     "contracts", "first_bad_field_preserves_suffix"),
    ("all products overflow", "src/fixed/mod.rs", SQUARE,
     "let _ = (rhs, r); Err(ConversionError::Range)", "generators", "properties::square_boundaries"),
    ("all products zero", "src/fixed/mod.rs", SQUARE,
     "let _ = (rhs, r); Ok(Self::ZERO)", "generators", "properties::square_boundaries"),
]


def exercise(root, target, test, broken):
    args = ["cargo", "test", "--locked", "--features", "alloc,proptest"]
    args += ["--lib"] if target == "lib" else ["--test", target]
    args += ["--", "--exact", test]
    env = dict(os.environ, CARGO_TARGET_DIR=str(root / "target"))
    if test == "native_words":
        args.append("--ignored")
        env.update(DEC_TEST_DIR=str(root / "words"), PINNED_LIBMPDEC="words")
    run = subprocess.run(args, cwd=root, env=env, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, timeout=600)
    status = "FAILED" if broken else "ok"
    if (run.returncode != (101 if broken else 0) or
            f"test {test} ... {status}" not in run.stdout or "running 1 test" not in run.stdout):
        print(run.stdout)
        raise RuntimeError(f"expected {test} to report {status}")
    if broken and test == "native_words" and "coverage changed for Dpd64" not in run.stdout:
        raise RuntimeError("native coverage guard did not fire")


def check_workloads(root):
    command = ["cargo", "bench", "--locked", "--features", "alloc", "--bench", "workloads"]
    path = root / "crates/numkit/examples/data/bills-2025.csv"
    before = path.read_text()
    for label, data, diagnostic in [
        ("original bills", before, None),
        ("missing bill", before[:before.rstrip().rfind("\n") + 1], "335"),
        ("wrong yield", before.replace("4.339000", "4.338000", 1), "published"),
    ]:
        path.write_text(data)
        run = subprocess.run(command, cwd=root, env=dict(os.environ, CARGO_TARGET_DIR=str(root / "target")),
                             text=True, capture_output=True, timeout=600)
        timings = [line for line in run.stdout.splitlines() if line.startswith("bill-quote,")]
        if diagnostic is None:
            passed = run.returncode == 0 and len(timings) == 1
        else:
            passed = run.returncode != 0 and not timings and diagnostic in run.stderr
        if not passed:
            print(run.stdout, run.stderr)
            raise RuntimeError(label)
        print("caught" if diagnostic else "baseline passed", label, flush=True)
    path.write_text(before)


def copy_workspace(root):
    for directory in ["crates", "integrations", "docs"]:
        shutil.copytree(directory, root / directory, ignore=shutil.ignore_patterns("target", ".git"))
    for filename in ["Cargo.lock", "Cargo.toml", "README.md", "SUPPORT.md"]:
        shutil.copy(filename, root)
    (root / "tools/kernels").mkdir(parents=True)
    shutil.copy("tools/kernels/workloads.rs", root / "tools/kernels")


def main(root):
    copy_workspace(root)
    (root / "words").mkdir()
    with (root / "words/generated.decTest").open("w") as f:
        subprocess.run([sys.executable, "tools/libmpdec.py", "7219", "200000", "words"],
                       check=True, stdout=f)
    for target, test in dict.fromkeys(m[-2:] for m in MUTATIONS):
        exercise(root, target, test, False)
        print("baseline passed", test, flush=True)
    for label, name, old, new, target, test in MUTATIONS:
        path = root / "crates/numkit" / name
        before = path.read_text()
        if old is not None and before.count(old) != 1:
            raise ValueError(f"stale mutation {label} in {name}")
        path.write_text(new if old is None else before.replace(old, new))
        try:
            exercise(root, target, test, True)
            print(f"caught {label} in {test}", flush=True)
        finally:
            path.write_text(before)
    check_workloads(root)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        main(Path(tmp))
