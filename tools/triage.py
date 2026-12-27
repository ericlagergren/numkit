"""Recheck every decNumber disagreement using the Python libmpdec backend."""
from collections import Counter, defaultdict
from pathlib import Path
import hashlib
import json
import decimal as d
import os
import re
import sys

names = dict(divideint="divide_int", remaindernear="remainder_near",
             squareroot="sqrt", reduce="normalize", nextminus="next_minus",
             nextplus="next_plus", nexttoward="next_toward",
             tointegral="to_integral_value", tointegralx="to_integral_exact")


def flags(values):
    result = {v.replace("_", "").upper() for v in values}
    # Python coalesces both specific division conditions.
    for condition in ("DIVISIONIMPOSSIBLE", "DIVISIONUNDEFINED"):
        if condition in result:
            result.remove(condition)
            result.add("INVALIDOPERATION")
    return result


def result(pair):
    return [pair[0], sorted(pair[1])]


def vectors(source):
    for precision in source:
        header = [precision] + [next(source) for _ in range(4)]
        p, e, lo, mode, clamp = [line.split()[1] for line in header]
        yield next(source).split(), int(p), int(e), int(lo), mode, int(clamp)


cases, log = sys.argv[1:]
differences = {}
with open(log) as results:
    for line in results:
        if re.match(r"^f[0-9]+ .* -> .* \| ", line):
            differences[line.split()[0]] = line.strip()
        if line.startswith("Ran "):
            summary = line.strip()

if not differences or sum(map(int, re.findall(r'": (\d+)', summary))) != len(differences):
    raise SystemExit("incomplete failure log")
counts = Counter()
classes = Counter()
records = defaultdict(list)
unresolved = 0
powers_checked = 0
power_differences = 0
with open(cases) as source:
    for tokens, p, e, lo, mode, clamp in vectors(source):
        index, op = tokens[:2]
        if index not in differences:
            continue
        line = differences.pop(index)
        arrow = tokens.index("->")
        args = list(map(d.Decimal, tokens[2:arrow]))
        c = d.Context(prec=p, Emax=e, Emin=lo, clamp=clamp,
                      rounding=getattr(d, "ROUND_" + mode.upper()), traps=[])
        value = getattr(c, names.get(op, op))(*args)
        reference = str(value), flags(k.__name__ for k, v in c.flags.items() if v)
        got = line.split(" | ")[1].split(" [p=")[0]
        rust = got.split()[0], flags(re.findall('"([A-Z_]+)"', got))
        oracle = tokens[arrow + 1], flags(tokens[arrow + 2:])
        side = "Rust" if reference == rust else "decNumber" if reference == oracle else "neither"
        counts[side] += 1
        a, b = map(d.Decimal, [rust[0], oracle[0]])
        if rust[0] == oracle[0]:
            change = "flags"
        else:
            same = a.is_nan() and b.is_nan() if a.is_nan() or b.is_nan() else a == b
            change = "representation" if same else "value"
            if rust[1] != oracle[1]:
                change += "+flags"
        classes[change] += 1
        records[op].append([index, p, e, lo, mode, clamp, tokens[2:arrow],
                            result(oracle), result(rust), result(reference), change, side])
        # Avoid using the power implementation to arbitrate disagreements
        # about power. The stress generator uses small integers and 1/2.
        if (op == "power" and args[0].is_finite() and args[0] and
                os.getenv("PROFILE") == "stress"):
            x, y = args
            wide = d.Context(prec=2000, Emax=99999, Emin=-99999)
            if y == d.Decimal("0.5"):
                # These mismatches involve perfect squares. Require an
                # exact root before using it as a reference.
                wide.traps[d.Inexact] = True
                expected = c.plus(wide.sqrt(x))
            else:
                wide.traps[d.Inexact] = True
                product = d.Decimal(1)
                for _ in range(abs(int(y))):
                    product = wide.multiply(product, x)
                expected = c.divide(d.Decimal(1), product) if y < 0 else c.plus(product)
            powers_checked += 1
            power_differences += int(expected != d.Decimal(rust[0]))
        # Only resolve a last-place math disagreement when flags match
        # and both direct and higher-precision libmpdec agree with Rust.
        ok = False
        if (side == "Rust" and op in ("ln", "log10", "exp", "power")
                and value.is_finite() and oracle[1] == rust[1] == {"INEXACT", "ROUNDED"}):
            high = c.copy()
            high.prec += 100
            high.clamp = 0
            rounded = c.plus(getattr(high, op)(*args))
            ulp = d.Decimal((0, (1,), value.as_tuple().exponent))
            delta = high.subtract(value, d.Decimal(oracle[0])).copy_abs()
            ok = str(rounded) == rust[0] and delta <= ulp
        if not ok:
            unresolved += 1
            if unresolved <= 10 or os.getenv("VERBOSE"):
                print(line, "Python", reference, "emax", e, "clamp", clamp)
if differences:
    raise SystemExit("unmatched diagnostic")
print(summary)
print("libmpdec agrees with", dict(counts), "unresolved", unresolved)
if powers_checked:
    print("independent power checks", powers_checked, "numeric discrepancies", power_differences)
print("differences by kind", dict(classes))
if output := os.getenv("TRIAGE_REPORT"):
    report = Path(output)
    report.write_text(json.dumps(records, sort_keys=True) + "\n")
    # Pin the individual outcomes, not just their counts. Sorting the flags
    # makes the identifier independent of Python's set iteration order.
    with Path(output + ".tsv").open("w") as f:
        for op, rows in sorted(records.items()):
            digest = hashlib.sha256(json.dumps(rows).encode()).hexdigest()
            print(op, len(rows), digest, sep="\t", file=f)
if unresolved or power_differences or os.getenv("STRICT"):
    raise SystemExit(1)
