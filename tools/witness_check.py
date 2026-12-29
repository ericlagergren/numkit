#!/usr/bin/env python3
"""Verify numkit rounding witnesses with integer arithmetic only.

The checker is standalone: it never links numkit, imports no rounding
helper and performs no floating-point computation. It re-derives every
bound and every rounding decision from the record with exact integers,
so a producer that understates a tail, moves an endpoint inward,
substitutes an expression, flips a tie or alters the result is rejected.

Trust assumptions:
- Python's `int` arithmetic is exact.
- The record format below is the only input; no external oracle is read.
- The record's expression string names the fixture the record is about.
  The checker proves the arithmetic of that expression, not that it
  models any external quantity.
- An `undecided` record certifies only that the stated enclosure cannot
  decide the rounding. Containment of the true value inside that
  enclosure is asserted by the producer, not re-derived here.

Usage: python3 tools/witness_check.py [--expect EXPR SCALE MODE COEFFICIENT] FILE [FILE ...]
Repeat --expect to supply the exact set of independently expected decisions.
Each file holds blank-line-separated records of `key value` lines.
Exit status is 0 when every record is accepted, 1 otherwise.

Record format, version 1. Required keys per record:
- always: version, expression, kind, scale, mode, status
- kind series, status decided: result, taylor-order, partial-sum, tail,
  lower, upper
- kind series, status undecided: lower, upper
- kind radical, status decided: result, value
Fractions are `numerator/denominator` with a positive denominator and a
nonnegative numerator. Supported expressions are `100*exp(1/20)` and
`sqrt(a)*sqrt(a)*p/q` with equal radicands. Supported modes are
half-even and half-up.
"""
import argparse
import re
import sys

VERSION = "1"
MODES = ("half-even", "half-up")
SERIES_EXPRESSION = "100*exp(1/20)"
RADICAL_FORM = re.compile(r"sqrt\(([0-9]+)\)\*sqrt\(([0-9]+)\)\*([0-9]+)/([0-9]+)")
MAX_SCALE = 60
MAX_ORDER = 500

BASE_KEYS = ("version", "expression", "kind", "scale", "mode", "status")
KEY_SETS = {
    ("series", "decided"): BASE_KEYS
    + ("result", "taylor-order", "partial-sum", "tail", "lower", "upper"),
    ("series", "undecided"): BASE_KEYS + ("lower", "upper"),
    ("radical", "decided"): BASE_KEYS + ("result", "value"),
}


class Reject(Exception):
    """The record is not a valid affirmative witness."""


def parse_int(text):
    digits = text.removeprefix("+")
    if not (digits.isascii() and digits.isdigit()):
        raise Reject(f"not a nonnegative integer: {text}")
    try:
        return int(digits)
    except ValueError:
        raise Reject("integer exceeds the verification budget") from None


def parse_fraction(text):
    num, slash, den = text.partition("/")
    if not slash:
        raise Reject(f"not a fraction: {text}")
    numerator, denominator = parse_int(num), parse_int(den)
    if denominator == 0:
        raise Reject(f"zero denominator: {text}")
    return numerator, denominator


def equal(left, right):
    return left[0] * right[1] == right[0] * left[1]


def less(left, right):
    return left[0] * right[1] < right[0] * left[1]


def add(left, right):
    return left[0] * right[1] + right[0] * left[1], left[1] * right[1]


def sub(left, right):
    return left[0] * right[1] - right[0] * left[1], left[1] * right[1]


def round_scaled(value, scale, mode):
    """Round the exact nonnegative value to a coefficient at scale."""
    numerator, denominator = value
    doubled = 2 * numerator * 10**scale
    quotient, remainder = divmod(doubled, denominator)
    if remainder == 0 and quotient % 2 == 1:
        # Exact tie: quotient = 2k+1 sits between k and k+1.
        low = quotient // 2
        if mode == "half-up" or low % 2 == 1:
            return low + 1
        return low
    units, fraction = divmod(numerator * 10**scale, denominator)
    return units + (2 * fraction > denominator)


def series_denominator(k):
    """Denominator 20^k k! of the k-th term of 100*exp(1/20)."""
    denominator = 1
    for i in range(1, k + 1):
        denominator *= 20 * i
    return denominator


def series_sum(order):
    """Exact partial sum of 100/(20^k k!) for k = 0 ..= order."""
    numerator, denominator = 100, 1
    for k in range(1, order + 1):
        factor = 20 * k
        numerator = numerator * factor + 100
        denominator *= factor
    return numerator, denominator


def check_common(record):
    kind, status = record.get("kind"), record.get("status")
    if (kind, status) not in KEY_SETS:
        raise Reject(f"unsupported kind and status: {kind} {status}")
    keys = KEY_SETS[(kind, status)]
    if set(record) != set(keys):
        missing = sorted(set(keys) - set(record))
        extra = sorted(set(record) - set(keys))
        raise Reject(f"keys do not match the form: missing {missing}, extra {extra}")
    if record["version"] != VERSION:
        raise Reject(f"unsupported version: {record['version']}")
    if record["mode"] not in MODES:
        raise Reject(f"unsupported mode: {record['mode']}")
    scale = parse_int(record["scale"])
    if scale > MAX_SCALE:
        raise Reject(f"scale exceeds the verification budget: {scale}")
    return scale


def check_series(record, scale):
    if record["expression"] != SERIES_EXPRESSION:
        raise Reject(f"unsupported expression: {record['expression']}")
    lower, upper = parse_fraction(record["lower"]), parse_fraction(record["upper"])
    if less(upper, lower):
        raise Reject("upper endpoint below the lower endpoint")
    mode = record["mode"]
    low_result = round_scaled(lower, scale, mode)
    high_result = round_scaled(upper, scale, mode)
    if record["status"] == "undecided":
        if low_result == high_result:
            raise Reject("enclosure decides the rounding but claims undecided")
        return None
    order = parse_int(record["taylor-order"])
    if order > MAX_ORDER:
        raise Reject(f"taylor order exceeds the verification budget: {order}")
    partial, tail = parse_fraction(record["partial-sum"]), parse_fraction(record["tail"])
    recomputed = series_sum(order)
    if not equal(partial, recomputed):
        raise Reject("partial sum does not match the stated taylor order")
    # First omitted term and geometric bound: from term order+1 on, each
    # term is at most 1/(20*(order+2)) of its predecessor, so the whole
    # tail is at most the first omitted term times step/(step-1).
    step = 20 * (order + 2)
    omitted = (100, series_denominator(order + 1))
    bound = (omitted[0] * step, omitted[1] * (step - 1))
    if less(tail, bound):
        raise Reject("tail bound is smaller than the geometric bound")
    if less(sub(partial, tail), lower) or less(upper, add(partial, tail)):
        raise Reject("endpoint excludes the proven interval")
    result = parse_int(record["result"])
    if low_result != result or high_result != result:
        raise Reject("endpoint does not round to the claimed result")
    return result


def check_radical(record, scale):
    match = RADICAL_FORM.fullmatch(record["expression"])
    if match is None:
        raise Reject(f"unsupported expression: {record['expression']}")
    radicands = (parse_int(match.group(1)), parse_int(match.group(2)))
    if radicands[0] != radicands[1]:
        raise Reject("radical factors do not share a radicand")
    numerator, denominator = parse_int(match.group(3)), parse_int(match.group(4))
    if denominator == 0:
        raise Reject("zero denominator in the expression")
    derived = (radicands[0] * numerator, denominator)
    value = parse_fraction(record["value"])
    if not equal(value, derived):
        raise Reject("stated value is not the exact product of the expression")
    result = parse_int(record["result"])
    if round_scaled(value, scale, record["mode"]) != result:
        raise Reject("exact value does not round to the claimed result")
    return result


def check_record(record):
    """Return the verified decision, or None for an undecided enclosure."""
    scale = check_common(record)
    if record["kind"] == "series":
        result = check_series(record, scale)
    else:
        result = check_radical(record, scale)
    if result is None:
        return None
    return record["expression"], scale, record["mode"], result


def parse_records(text):
    found = False
    for number, block in enumerate(text.split("\n\n"), start=1):
        if not block.strip():
            continue
        record = {}
        for line in block.splitlines():
            if not line.strip():
                continue
            key, separator, value = line.partition(" ")
            if not separator or not value.strip() or " " in value:
                raise Reject(f"record {number}: malformed line: {line}")
            if key in record:
                raise Reject(f"record {number}: duplicate key: {key}")
            record[key] = value
        found = True
        yield number, record
    if not found:
        raise Reject("no witness records")


def extract_records(text):
    """Keep only the single witness block in a producer transcript."""
    lines = text.splitlines()
    begins = [i for i, line in enumerate(lines) if line == "witness-begin"]
    ends = [i for i, line in enumerate(lines) if line == "witness-end"]
    if not begins and not ends:
        return text
    if len(begins) != 1 or len(ends) != 1 or begins[0] >= ends[0]:
        raise Reject("expected one ordered witness-begin and witness-end pair")
    return "\n".join(lines[begins[0] + 1:ends[0]])


def main(argv):
    parser = argparse.ArgumentParser(description="Verify integer-only rounding witnesses.")
    parser.add_argument(
        "--expect", action="append", nargs=4, metavar=("EXPR", "SCALE", "MODE", "COEFFICIENT"),
        help="require this decision as part of the exact set of verified decisions",
    )
    parser.add_argument("files", nargs="+")
    args = parser.parse_args(argv[1:])
    try:
        expected = {(expr, parse_int(scale), mode, parse_int(result))
                    for expr, scale, mode, result in args.expect or []}
    except Reject as rejection:
        print(f"invalid expected decision: {rejection}", file=sys.stderr)
        return 1
    certified = set()
    failed = False
    for path in args.files:
        try:
            with open(path, encoding="utf-8") as handle:
                text = extract_records(handle.read())
            for _, record in parse_records(text):
                claim = check_record(record)
                if claim is not None:
                    certified.add(claim)
        except (Reject, OSError, UnicodeError) as rejection:
            print(f"{path}: rejected: {rejection}", file=sys.stderr)
            failed = True
    if failed:
        return 1
    if args.expect is not None and certified != expected:
        print(f"expected decisions differ: missing {sorted(expected - certified)}, "
              f"unexpected {sorted(certified - expected)}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
