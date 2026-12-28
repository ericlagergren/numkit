"""Reconcile contract witnesses with Cargo logs and summarize LLVM coverage."""
import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import re
import sys
import tomllib


def sources():
    for root in [Path("crates/numkit/src"), Path("crates/real/src")]:
        for path in sorted(root.rglob("*.rs")):
            module = path.parts[3].split(".")[0] if root == Path("crates/numkit/src") else "real"
            yield path, module


def witnesses(log, root):
    target = None
    passed, ignored = set(), set()
    text = Path(log).read_text()
    for path in (Path(root) / "tests").glob("*.rs"):
        if not re.search(rf"Running (?:crates/(?:numkit|real)/)?tests/{re.escape(path.name)} ", text):
            raise ValueError(f"missing integration target {path}")
    for line in text.splitlines():
        if line.strip().startswith(("Running ", "Doc-tests ")):
            target = None
            match = re.search(r"Running (?:unittests )?(?:crates/(?:numkit|real)/)?(?:tests|src)/(\w+)\.rs ", line)
            if match:
                target = match[1]
        m = re.fullmatch(r"test (\S+) \.\.\. (ok|ignored(?:, .*)?)", line)
        if m and target:
            (passed if m[2] == "ok" else ignored).add(f"{target}/{m[1]}")
    observed = {key.split("/")[0] for key in passed | ignored}
    for path in (Path(root) / "tests").glob("*.rs"):
        if path.stem not in observed:
            raise ValueError(f"empty integration target {path}")
    # The optional x86 timing harness runs alone in release mode. It is
    # neither a correctness witness nor an external reference suite.
    ignored.discard("lib/simd::timings::batch_parse")
    return passed, ignored


def check(log, real):
    all_passed, ignored = witnesses(log, "crates/numkit")
    real_passed, real_ignored = witnesses(real, "crates/real")
    external = {"dectest/dectest", "dectest/native_words", "dpd/dpd", "transcendental/mpfr",
                "interval_decimal_trig/mpfr", "native_power/mpfr", "serialization/decimal_binary_last_byte",
                "word_functions/mpfr_full", "precision_budgets/large_workspaces",
                "precision_budgets/wide_complex_powers_and_balls_keep_every_digit"}
    external.update(f"differential/{name}" for name in
                    ["arithmetic", "bid", "extended_math", "fixed", "fixed_trig", "rounding_policies", "trig"])
    if ignored != external or real_ignored != {"evidence/cost_by_width"}:
        raise ValueError(f"changed external tests: {ignored ^ external}, real: {real_ignored}")
    benches = {}
    for build, path in [("all", "crates/numkit/Cargo.toml"), ("real", "crates/real/Cargo.toml")]:
        benches[build] = {b["name"] for b in tomllib.loads(Path(path).read_text())["bench"]}
    modules = set()
    missing = set()
    with open("docs/roadmap/contracts.tsv") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if not all(row.values()) or row['status'] not in ('partial', 'missing', 'verified'):
                raise ValueError(row)
            modules.update(row['modules'].split())
            passed = {'all': all_passed, 'real': real_passed}[row['build']]
            missing.update(set(row['tests'].split()) - passed)
            if row['bench'] not in benches[row['build']] and not row['bench'].startswith("none-"):
                raise ValueError(row['bench'])
    changed = modules ^ {module for _, module in sources()}
    if changed or missing:
        raise ValueError(f"changed modules {sorted(changed)}, missing tests {sorted(missing)}")
    print(f"Checked {len(modules)} modules against {len(all_passed)} root and "
          f"{len(real_passed)} real test names, {len(ignored)} external tests")


def check_floors(totals):
    with open("crates/numkit/tests/support/coverage.tsv") as f:
        rules = list(csv.DictReader(f, delimiter="\t"))
    if not rules:
        raise ValueError("no module coverage baselines")
    for rule in rules:
        name = rule["module"]
        for i, metric in [(0, "lines"), (2, "regions")]:
            required = int(rule[metric + "_percent"])
            hit, total = totals[name][i], totals[name][i + 1]
            if not total or hit * 100 < required * total:
                raise ValueError(f"{name}: {hit}/{total} {metric} covered, require {required}%")


def summaries(report):
    data, = json.loads(Path(report).read_text())["data"]
    return {Path(f["filename"]).resolve(): f["summary"] for f in data["files"]}


def coverage(report, floors, branches, real=None):
    files = summaries(report)
    if real:
        root = Path("crates/real/src").resolve()
        files.update({p: s for p, s in summaries(real).items() if p.is_relative_to(root)})
    totals = defaultdict(Counter)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["module", "file", "lines_hit", "lines", "regions_hit", "regions",
                     "branches_hit", "branches"])
    for path, module in sources():
        if module == "proofs" or path.name == "proofs.rs":
            module = "proofs"
        elif path.name == "tests.rs":
            module = "tests"
        elif path.parent.name == "elementary" and path.name in ("constants.rs", "stirling.rs", "tables.rs"):
            module = "generated"
        stats = files.get(path.resolve(), {})
        values = [stats.get(metric, {}).get(key, 0) for metric in ("lines", "regions", "branches")
                  for key in ("covered", "count")]
        writer.writerow([module, path, *values])
        totals[module].update(dict(enumerate(values)))
    if not any(c[0] for c in totals.values()):
        raise ValueError("no production coverage found")
    for module, stats in sorted(totals.items()):
        writer.writerow([module, "TOTAL", *[stats[i] for i in range(6)]])
    if floors:
        check_floors(totals)
    if branches and not any(c[4] for c in totals.values()):
        raise ValueError("no branch coverage recorded")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--tests", nargs=2, metavar=("ALL_LOG", "REAL_LOG"))
    group.add_argument("--coverage", metavar="LLVM_JSON")
    parser.add_argument("--include-real", metavar="REAL_JSON")
    parser.add_argument("--check-floors", action="store_true")
    parser.add_argument("--require-branches", action="store_true")
    args = parser.parse_args()
    if args.tests:
        check(*args.tests)
    else:
        coverage(args.coverage, args.check_floors, args.require_branches, args.include_real)
