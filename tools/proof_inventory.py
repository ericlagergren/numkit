"""Run a proof suite from the repository root and check its reviewed inventory.

lean.txt has a filename, namespace and theorem names per row. z3.txt lists
the exact PASS names under each Python filename. verus.txt lists executable
definitions with solver queries, excluding derived trait impls. Update in review when
adding or retiring targets. For changed Lean files compare the elaborated
types against the PR base. The meanings of referenced definitions and
correspondence with Rust still require separate checks.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile


PROOFS = Path("proofs")
NATIVE = {"Decimal.Gamma.factorial_width", "Decimal.Gaussian.depth"}


def compare(label, expected, actual):
    if not expected:
        raise ValueError(f"{label}: empty inventory")
    duplicates = [name for name, count in Counter(expected).items() if count != 1]
    if duplicates:
        raise ValueError(f"{label}: duplicate inventory entries {duplicates}")
    missing = Counter(expected) - Counter(actual)
    extra = Counter(actual) - Counter(expected)
    if missing or extra:
        raise ValueError(f"{label}: missing {list(missing)}, extra or duplicate {list(extra)}")


def targets_for(suite, lines):
    targets = {}
    if suite == "lean":
        for row in lines:
            filename, namespace, *names = row.split()
            targets.setdefault(filename, []).extend(f"{namespace}.{n}" for n in names)
    elif suite == "z3":
        for row in lines:
            if row.startswith("[") and row.endswith("]"):
                filename = row[1:-1]
                if filename in targets:
                    raise ValueError(f"duplicate inventory section {filename}")
                targets[filename] = []
            else:
                targets[filename].append(row)
    else:
        targets[suite] = lines
    return targets


def lean_types(source, names):
    # Ask the pinned elaborator about the statements, including implicit
    # arguments and coercions. Proof bodies and formatting may change.
    marker = "----- reviewed declaration -----"
    queries = "\nset_option pp.all true\n"
    for name in names:
        queries += f'\n#eval IO.println "{marker}"\n#check @{name}\n'
    output = run(["lean", "-DwarningAsError=true", "--stdin"], source + queries)
    types = output.split(marker)[1:]
    if len(types) != len(names):
        raise ValueError("Incomplete Lean type report")
    return [re.sub(r"_private\._stdin\.\d+\.", "", ty.strip()) for ty in types]


def preserve_types(base, path, names):
    original = run(["git", "show", f"{base}:{path}"])
    current = path.read_text()
    if original != current:
        before = lean_types(original, names)
        after = lean_types(current, names)
        for name, old, new in zip(names, before, after):
            if old != new:
                raise ValueError(f"{path}: changed reviewed type for {name}\n- {old}\n+ {new}")


def preserve(base):
    # A PR deleting both a harness and its entry must still fail. Ignore only
    # inventories which did not exist at adoption, never a bad revision.
    paths = [str(PROOFS / f"{suite}.txt") for suite in ("lean", "z3", "verus", "kani", "trust")]
    for filename in run(["git", "ls-tree", "-r", "--name-only", base, "--", *paths]).splitlines():
        path = Path(filename)
        old = targets_for(path.stem, run(["git", "show", f"{base}:{filename}"]).splitlines())
        new = targets_for(path.stem, path.read_text().splitlines())
        for key, names in old.items():
            missing = set(names) - set(new.get(key, []))
            if missing:
                raise ValueError(f"{filename} {key}: removed reviewed checks {sorted(missing)}")
            if path.stem == "lean":
                preserve_types(base, PROOFS / key, names)


def run(command, source=None):
    result = subprocess.run(command, input=source, text=True, stdout=subprocess.PIPE)
    if result.returncode:
        print(result.stdout, end="")
        result.check_returncode()
    return result.stdout


def lean(path, expected):
    # Query the elaborated environment in the same invocation as the proof.
    # A comment swallowing a declaration or an early exit must fail here.
    queries = "".join(f"\n#print axioms {name}" for name in expected)
    output = run(["lean", "-DwarningAsError=true", "--stdin"], path.read_text() + queries)
    checked = []
    for name, axioms in re.findall(
        r"'([^']+)' (?:does not depend on any axioms|depends on axioms: \[([^\]]*)\])",
        output,
    ):
        name = re.sub(r"^_private\._stdin\.\d+\.", "", name)
        allowed = {"propext", "Classical.choice", "Quot.sound"}
        if name in NATIVE:
            allowed.add("Lean.ofReduceBool")
        for axiom in axioms.replace(",", " ").split():
            if axiom not in allowed:
                raise ValueError(f"{name}: unreviewed axiom {axiom}")
        checked.append(name)
    compare(path, expected, checked)


VERUS = ["verus", "--crate-type", "lib", "proofs/rounding.rs", "--edition=2024",
         "--output-json", "--time-expanded"]


def functions(report):
    # The pinned Verus reports checked functions in its timing breakdown.
    for module in report["times-ms"]["smt"]["smt-run-module-times"]:
        yield from module["function-breakdown"]


def reject_faults(root):
    shutil.copytree("crates/numkit/src", root / "crates/numkit/src")
    shutil.copytree(PROOFS, root / PROOFS)
    faults = [
        ("crates/numkit/src/bounded/limbs.rs", "if n > 154 {", "if n >= 154 {",
         "wide_limbs", "cut", "precondition"),
        ("crates/numkit/src/midpoint.rs", "if tail && matches!(half,", "if !tail && matches!(half,",
         "midpoint", "with_tail", "postcondition"),
        ("crates/numkit/src/bounded/bridge.rs", "d == 1 || at_least", "d <= 2 || at_least",
         "bridge", "interval", "postcondition"),
        ("crates/numkit/src/bounded/compact.rs", "v >= powers[k]", "v < powers[k]",
         "compact", "compact_digits", "precondition"),
        ("crates/numkit/src/interchange/divide.rs", "|| b.coeff == 0 {", "|| b.coeff == 0 || b.coeff != 0 {",
         "divide", "quotient", "postcondition"),
    ]
    for file, old, new, module, function, condition in faults:
        source = (root / file).read_text()
        if source.count(old) != 1:
            raise ValueError(f"{file}: no unique mutation site for {old!r}")
        (root / file).write_text(source.replace(old, new))
        result = subprocess.run(VERUS + ["--verify-only-module", module, "--verify-function",
                                        function, "--", "-D", "warnings"],
                                cwd=root, capture_output=True, text=True)
        (root / file).write_text(source)
        if result.returncode != 1 or f"error: {condition} not satisfied" not in result.stderr:
            raise ValueError(f"{file}: expected a failed {condition}, got {result.stderr}")
        report = json.loads(result.stdout)
        failed = [f["def-path"] for f in functions(report) if not f["success"]]
        if failed != [f"{module}::{function}"] or report["verification-results"]["errors"] != 1:
            raise ValueError(f"{file}: unexpected failures {failed}")
        print(f"Verus rejected {old!r} -> {new!r} in {failed[0]}")


def verus():
    output = run(VERUS + ["--", "-D", "warnings"])
    report = json.loads(output)
    result = report["verification-results"]
    if not result["success"] or not result["is-verifying-entire-crate"]:
        raise ValueError(f"Incomplete Verus run: {result}")
    checked = []
    for item in functions(report):
        name = item["def-path"]
        if not item["success"]:
            raise ValueError(f"Verification failed for {name}")
        if item["mode:"] == "exec" and not name.startswith("<") and item["rlimit"] > 0:
            checked.append(name)
    compare("verus", (PROOFS / "verus.txt").read_text().splitlines(), checked)
    print(f"Verus verified {result['verified']} obligations including {len(checked)} executable definitions")
    with tempfile.TemporaryDirectory() as temp:
        reject_faults(Path(temp))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", choices=("lean", "z3", "verus", "preserve"))
    parser.add_argument("--base", help="reviewed revision for preserve")
    args = parser.parse_args()
    suite = args.suite
    if suite == "preserve":
        if not args.base:
            parser.error("preserve requires --base")
        return preserve(args.base)
    if suite == "verus":
        return verus()
    targets = targets_for(suite, (PROOFS / f"{suite}.txt").read_text().splitlines())
    suffix = "*.lean" if suite == "lean" else "*.py"
    compare(suite, list(targets), [p.name for p in PROOFS.glob(suffix)])
    for filename, expected in targets.items():
        path = PROOFS / filename
        print(f"Checking {path}", flush=True)
        if suite == "lean":
            lean(path, expected)
        else:
            output = run([sys.executable, str(path)])
            compare(path, expected, re.findall(r"^PASS (.+)$", output, re.MULTILINE))
    print(f"{suite}: checked {sum(map(len, targets.values()))} targets in {len(targets)} files")


if __name__ == "__main__":
    main()
