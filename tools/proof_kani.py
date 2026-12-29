"""Check Kani's report for the whole crate, or exercise the pilot in a copy."""
import argparse
from collections import Counter
import json
from pathlib import Path
import shutil
import subprocess
import tempfile


RADIX = Path("crates/numkit/src/coeff/radix.rs")
CONTRACT = RADIX.with_suffix("") / "contract.rs"
PREFIX = "coeff::radix::proofs::radix_"
ROUND = "proofs::half_even_from_lean"
SIGNED = "fixed::scaled::proofs::signed_at"
# Change just one operation. Match the failed assertion in the designated harness.
FAULTS = [
    (Path("crates/numkit/src/fixed/mod.rs"), "(self.raw() as i128).checked_add(rhs.raw() as i128)",
     "(self.raw() as i128).checked_sub(rhs.raw() as i128)", "proofs::fixed64_checked_add", "fixed64 sum or range"),
    (Path("crates/numkit/src/literal/parse.rs"), "if !digits.is_empty() {",
     "if digits.len() > 1 {", "proofs::saturated_exponent", "exponent suffix"),
    (Path("crates/numkit/src/fixed/kernel.rs"),
     "if is_zero(&b) {\n        return Err(ConversionError::DivisionByZero);",
     "if is_zero(&b) {\n        return Err(ConversionError::Range);",
     "proofs::fixed64_zero_divisor", "zero divisor"),
    (Path("crates/numkit/src/fixed/mod.rs"), "self.checked_mul_to(rhs, r)",
     "let _ = (rhs, r); Ok(Self::ZERO)", "proofs::fixed32_double", "double or range"),
    (RADIX, "y + carry as u64", "y | carry as u64", PREFIX + "add", "radix add identity"),
    (RADIX, "y + borrow as u64", "y | borrow as u64", PREFIX + "sub", "radix sub identity"),
    (CONTRACT, "x < RADIX && y < RADIX", "x < RADIX && y < RADIX && !_c",
     PREFIX + "domain", "radix domain preserved"),
    (CONTRACT, "result == total", "result <= total", PREFIX + "sum_contract", "radix sum preserved"),
    (CONTRACT, "restored == minuend", "restored <= minuend",
     PREFIX + "difference_contract", "radix difference preserved"),
    (Path("crates/numkit/src/midpoint.rs"), "last % 2 == 1", "last % 2 == 0", ROUND, "Lean tie"),
    (Path("crates/numkit/src/fixed/mod.rs"), "if neg && n == 1 << 127 {", "if !neg && n == 1 << 127 {",
     SIGNED, "scaled128 signed range"),
]
PILOT = [name for _, _, _, name, _ in FAULTS]


class ReachabilityError(ValueError):
    """Kani can return success even when these obligations are unreachable."""


def inventory(alloc):
    expected = {}
    for line in Path("proofs/kani.txt").read_text().splitlines():
        feature, name, bound, *covers = line.split()
        if feature not in ("alloc", "both") or name in expected or len(covers) > 1:
            raise ValueError(f"Invalid Kani inventory row: {line}")
        if alloc or feature == "both":
            expected[name] = (None if bound == "-" else int(bound), int(covers[0]) if covers else 0)
    return expected


def validate(report, expected, failure=None):
    if report["run_state"] != "COMPLETE" or report["outcome"]["kind"] != "COMPLETED":
        raise ValueError("Incomplete Kani verification")
    settings = report["configuration"]["checks"]
    for key in ("overflow", "memory_safety", "unwinding", "assertion_reach_checks", "undefined_function"):
        if not settings[key]:
            raise ValueError(f"Kani disabled {key}")
    harnesses = report["harnesses"]
    actual = Counter(h["name"] for h in harnesses)
    wanted = Counter(expected.keys())
    if not expected or actual != wanted:
        raise ValueError(f"Kani harnesses missing {wanted - actual}, unexpected {actual - wanted}")
    for h in harnesses:
        name = h["name"]
        bound, required = expected[name]
        attrs = h["attributes"]
        if (h["crate_name"] != "numkit" or h["resolved_unwind"] != bound
                or attrs["should_panic"] or attrs["stubs"] or attrs["verified_stubs"]):
            raise ValueError(f"{name}: unexpected bounds, crate or harness attributes")
        outcome = h["outcome"]
        if outcome["kind"] != "COMPLETED":
            raise ValueError(f"{name}: {outcome}")
        checks = h["checks"]
        if failure:
            errors = h["failed_properties"]
            if (outcome["verdict"] != "FAILURE" or len(errors) != 1
                    or errors[0]["description"] != json.dumps(failure)
                    or errors[0]["status"] != "FAILURE" or errors[0]["class"] != "panic"
                    or checks["success"] + len(checks["unreachable"]) + 1 != checks["total"]):
                raise ValueError(f"{name}: expected only {failure!r} to fail, got {errors}")
            continue
        # A callee can have an impossible error path. Every assertion in the
        # harness itself must be reachable. Radix and HalfEven also check callees.
        unreachable = checks["unreachable"]
        if (outcome["verdict"] != "SUCCESS"
                or checks["success"] + len(unreachable) != checks["total"]):
            raise ValueError(f"{name}: unexpected checks {checks}")
        if unreachable and (name.startswith(PREFIX) or name == ROUND
                            or any(p.startswith(name + ".") for p in unreachable)):
            raise ReachabilityError(f"{name}: unreachable checks {unreachable}")
        if not checks["success"]:
            raise ValueError(f"{name}: no successful checks")
        covers = h["covers"]
        if covers["total"] < required:
            raise ValueError(f"{name}: missing covers {covers}")
        if len(set(covers["satisfied"])) != covers["total"]:
            raise ReachabilityError(f"{name}: unsatisfied covers {covers}")


def verify(root, alloc, selected=(), failure=None):
    expected = inventory(alloc)
    cmd = ["cargo", "kani", "-p", "numkit", "--output-format", "terse", "-Z", "export-json"]
    cmd += ["--features", "alloc"] if alloc else ["--no-default-features"]
    if selected:
        expected = {k: expected[k] for k in selected}
        cmd.append("--exact")
        for name in selected:
            cmd += ["--harness", name]
    with tempfile.TemporaryDirectory() as tmp:
        report = Path(tmp) / "result.json"
        # Concurrent Kani runs can overwrite each other's instrumented files.
        # The mutation suite already has its own private workspace.
        if not selected:
            cmd += ["--target-dir", str(Path(tmp) / "target")]
        result = subprocess.run(cmd + ["--export-json", str(report)], cwd=root)
        if result.returncode != (1 if failure else 0):
            raise ValueError(f"Unexpected Kani exit {result.returncode}, expected failure {failure!r}")
        validate(json.loads(report.read_text()), expected, failure)


def copy_workspace(root):
    # Copy only the workspace inputs. Reuse dependency builds across edits.
    for directory in ("crates", "integrations", "proofs", "docs/guides"):
        shutil.copytree(directory, root / directory, ignore=shutil.ignore_patterns("target"))
    for file in ("Cargo.toml", "Cargo.lock", "SUPPORT.md"):
        shutil.copy(file, root)


def retry_control(root):
    # This is a finite Rust comparison. A dropped sticky bit must change
    # the rounded coefficient at a tie, with the scale unchanged.
    test = "fixed::scaled::tests::retry_from_original"
    cmd = ["cargo", "test", "-p", "numkit", "--locked", "--color", "never",
           "--lib", test, "--", "--exact"]
    baseline = subprocess.check_output(cmd, cwd=root, text=True)
    if f"test {test} ... ok" not in baseline.splitlines():
        raise ValueError(f"{test}: missing clean test result")
    path = root / "crates/numkit/src/fixed/scaled.rs"
    source = path.read_text()
    old = "Self::at(v, s - 1, r)"
    if source.count(old) != 1:
        raise ValueError("No unique signed retry")
    path.write_text(source.replace(old, "Self::at(Value { tail: false, ..v }, s - 1, r)"))
    result = subprocess.run(cmd, cwd=root, text=True, stdout=subprocess.PIPE)
    path.write_text(source)
    if (result.returncode != 101 or f"test {test} ... FAILED" not in result.stdout.splitlines()
            or "left: Ok((4000000000000000, -128))" not in result.stdout
            or "right: Ok((4000000000000001, -128))" not in result.stdout):
        raise ValueError(f"{test}: expected a one-unit error on retry, got {result.stdout}")
    print(f"{test} rejected a missing sticky bit on retry")


def replay(root, base):
    # The first PR has no previous contract. A missing revision is an error.
    files = subprocess.check_output(["git", "ls-tree", "-r", "--name-only", base, "--",
                                     str(CONTRACT.parent)], text=True).splitlines()
    if str(CONTRACT) not in files:
        return

    def reviewed(path):
        return subprocess.check_output(["git", "show", f"{base}:{path}"])

    contract = root / CONTRACT
    harness = contract.with_name("proofs.rs")
    old_contract = reviewed(CONTRACT)
    old_harness = reviewed(CONTRACT.with_name("proofs.rs"))
    current_contract, current_harness = contract.read_bytes(), harness.read_bytes()
    contract.with_name("baseline.rs").write_bytes(old_contract)
    harness.write_bytes(old_harness)
    try:
        # Never let a changed predicate restrict the old arithmetic proof.
        if current_contract != old_contract:
            contract.write_bytes(old_contract)
            verify(root, True, [PREFIX + "add", PREFIX + "sub"])
            contract.write_bytes(current_contract)
        # Replay the old implications as well, so a coordinated edit to a
        # comparison harness cannot hide a weaker contract.
        if current_harness != old_harness:
            verify(root, True, [name for name in PILOT if name.startswith(PREFIX)])
    finally:
        contract.write_bytes(current_contract)
        harness.write_bytes(current_harness)


def require_controls(previous):
    """Every newly listed proof needs reachable witnesses and a named fault."""
    for name, (_, covers) in inventory(True).items():
        if name not in previous and (not covers or name not in PILOT):
            raise ValueError(f"{name}: new proof requires covers and a mutation")


def mutations(root, base):
    copy_workspace(root)
    retry_control(root)
    if base:
        prior = subprocess.check_output(["git", "show", f"{base}:proofs/kani.txt"], text=True)
        require_controls({line.split()[1] for line in prior.splitlines()})
        replay(root, base)
    verify(root, True, PILOT)
    # An equivalent rewrite must still satisfy the original contract.
    source = (root / RADIX).read_text()
    original = "y + carry as u64"
    if source.count(original) != 1:
        raise ValueError("No unique carry expression")
    (root / RADIX).write_text(source.replace(original, "carry as u64 + y"))
    verify(root, True, [PREFIX + "add"])
    (root / RADIX).write_text(source)
    for path, old, new, name, failure in FAULTS:
        source = (root / path).read_text()
        if source.count(old) != 1:
            raise ValueError(f"{path}: no unique mutation site for {old!r}")
        print(f"Checking {name} rejects {old!r} -> {new!r}", flush=True)
        (root / path).write_text(source.replace(old, new))
        verify(root, True, [name], failure)
        (root / path).write_text(source)
    print(f"Rejected all {len(FAULTS)} deliberate faults at the expected assertions")
    # The pinned Kani exits zero for both an empty domain and an omitted
    # carry case. Exercise the report checks with those exact regressions.
    harness = root / CONTRACT.with_name("proofs.rs")
    source = harness.read_text()
    call = "let out = add(x, y, c);"
    if source.count(call) != 1:
        raise ValueError("No unique radix addition call")
    for condition in ("x >= BASE", "!c"):
        harness.write_text(source.replace(call, f"kani::assume({condition});\n    {call}"))
        try:
            verify(root, True, [PREFIX + "add"])
        except ReachabilityError as error:
            print(f"Rejected assumption {condition!r}: {error}")
        else:
            raise ValueError(f"The harness accepted assumption {condition!r}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", choices=["alloc", "core", "mutations"])
    parser.add_argument("--base", help="reviewed revision for the mutation suite")
    args = parser.parse_args()
    if args.suite == "mutations":
        with tempfile.TemporaryDirectory() as temp:
            mutations(Path(temp), args.base)
    else:
        verify(Path.cwd(), args.suite == "alloc")
