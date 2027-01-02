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
    for root in ("crates/numkit/src", "crates/finance/src"):
        for path in sorted(Path(root).rglob("*.rs")):
            yield path, path.parts[3].split(".")[0]


def suites(root):
    """Map each integration target to its source files."""
    tests = Path(root) / "tests"
    found = {path.stem: [path] for path in tests.glob("*.rs")}
    for main in tests.glob("*/main.rs"):
        found[main.parent.name] = sorted(set(main.parent.glob("*.rs")) - {main})
    return found


def witnesses(log, root):
    target = None
    passed, ignored = set(), set()
    text = Path(log).read_text()
    for name in suites(root):
        if not re.search(rf"Running (?:crates/[^/]+/)?tests/{re.escape(name)}(?:/main)?\.rs ", text):
            raise ValueError(f"missing integration target {name}")
    for line in text.splitlines():
        if line.strip().startswith(("Running ", "Doc-tests ")):
            target = None
            match = re.search(r"Running (?:unittests )?(?:crates/[^/]+/)?(?:tests|src)/(\w+)(?:/main)?\.rs ", line)
            if match:
                target = match[1]
        m = re.fullmatch(r"test (\S+) \.\.\. (ok|ignored(?:, .*)?)", line)
        if m and target:
            (passed if m[2] == "ok" else ignored).add(f"{target}/{m[1]}")
    for name, files in suites(root).items():
        for path in files:
            # A file under a target with its own main.rs is one of its modules.
            prefix = f"{name}/" if path.stem == name else f"{name}/{path.stem}::"
            # Cost-sensitive Real modules run inside the library test build.
            # Require a witness for every file under its actual module path.
            if name == "real":
                private = "lib/instrumented::"
                prefix = private if path.stem == "instrumented" else (prefix, private + path.stem + "::")
            if not any(key.startswith(prefix) for key in passed | ignored):
                raise ValueError(f"no tests ran from {path}")
    # Optional timings run alone in release mode. They are
    # neither correctness witnesses nor external reference suites.
    ignored.discard("decimal_stream/bench_streaming_dot")
    ignored.discard("certified_gaussian_bench/gaussian_refinement_bench")
    ignored.discard("lib/reduction::big::batch::columns::tests::bench_decimal_dot_columns")
    ignored.discard("lib/reduction::big::batch::tests::measure_inline_dot")
    ignored.discard("lib/simd::timings::batch_parse")
    ignored.discard("lib/interchange::products::paired")
    ignored.discard("lib/interchange::neon::products::paired")
    return passed, ignored


def check(log):
    all_passed, ignored = witnesses(log, "crates/numkit")
    finance_passed, finance_ignored = witnesses(log, "crates/finance")
    all_passed |= finance_passed
    ignored |= finance_ignored
    external = {"dectest/dectest", "dectest/native_words", "dpd/dpd", "transcendental/mpfr",
                "interval_decimal_trig/mpfr", "native_power/mpfr", "serialization/decimal_binary_above_ten_million_digits",
                "word_functions/mpfr_full", "real/evidence::cost_by_width",
                "large_trig/runtime_scales_have_no_budget", "decimal_contracts/pi_above_default_budget"}
    # Slow without optimization. CI also runs them in release mode.
    external.update(f"wide_precision/{name}" for name in
                    ["coefficient_and_series_above_ten_million_digits",
                     "constants_past_one_hundred_thousand_digits",
                     "directed_special_functions_beyond_previous_limits",
                     "exact_conversions_have_no_digit_limit",
                     "gamma_series_above_4096",
                     "logarithms_next_to_one",
                     "long_operands_next_to_a_midpoint",
                     "trigonometry_of_a_huge_argument",
                     "wide_complex_powers_and_balls_keep_every_digit"])
    external.update(f"differential/{name}" for name in
                    ["arithmetic", "bid", "extended_math", "fixed", "fixed_trig", "rounding_policies", "trig"])
    if ignored != external:
        raise ValueError(f"changed external tests: {ignored ^ external}")
    benches = {b["name"] for b in tomllib.loads(Path("crates/numkit/Cargo.toml").read_text())["bench"]}
    modules = set()
    missing = set()
    with open("docs/roadmap/contracts.tsv") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if not all(row.values()) or row['status'] not in ('partial', 'missing', 'tested'):
                raise ValueError(row)
            modules.update(row['modules'].split())
            if row['build'] != 'all':
                raise ValueError(row['build'])
            missing.update(set(row['tests'].split()) - all_passed)
            if row['bench'] not in benches and not row['bench'].startswith("none-"):
                raise ValueError(row['bench'])
    changed = modules ^ {module for _, module in sources()}
    if changed or missing:
        raise ValueError(f"changed modules {sorted(changed)}, missing tests {sorted(missing)}")
    print(f"Checked {len(modules)} modules against "
          f"{len(all_passed)} test names, {len(ignored)} external tests")


def check_floors(totals, *, branches=False):
    with open("crates/numkit/tests/support/coverage.tsv") as f:
        rules = list(csv.DictReader(f, delimiter="\t"))
    if not rules:
        raise ValueError("no module coverage baselines")
    metrics = [(4, "branches")] if branches else [(0, "lines"), (2, "regions")]
    for rule in rules:
        name = rule["module"]
        for i, metric in metrics:
            required = int(rule[metric + "_percent"])
            if not 0 < required <= 100:
                raise ValueError(f"{name}: invalid {metric} floor")
            hit, total = totals[name][i], totals[name][i + 1]
            if not total or hit * 100 < required * total:
                raise ValueError(f"{name}: {hit}/{total} {metric} covered, require {required}%")


def summaries(report):
    data, = json.loads(Path(report).read_text())["data"]
    return {Path(f["filename"]).resolve(): f["summary"] for f in data["files"]}


def counters(values):
    # Distinguish "no instrumentation" from zero executed branches.
    for hit, count in zip(values[::2], values[1::2], strict=True):
        if not 0 <= hit <= count:
            raise ValueError("invalid LLVM counters")
        yield from (hit, count) if count else ("", "")


def coverage(report, floors, branches):
    files = summaries(report)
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
        writer.writerow([module, path, *counters(values)])
        totals[module].update(dict(enumerate(values)))
    if not any(c[0] for c in totals.values()):
        raise ValueError("no production coverage found")
    for module, stats in sorted(totals.items()):
        writer.writerow([module, "TOTAL", *counters([stats[i] for i in range(6)])])
    if floors:
        check_floors(totals)
    if branches:
        check_floors(totals, branches=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--tests", metavar="ALL_LOG")
    group.add_argument("--coverage", metavar="LLVM_JSON")
    parser.add_argument("--check-floors", action="store_true")
    parser.add_argument("--require-branches", action="store_true")
    args = parser.parse_args()
    if args.tests:
        check(args.tests)
    else:
        coverage(args.coverage, args.check_floors, args.require_branches)
