"""Independent decisions for decNumber comparisons. No voting or tolerance."""
from collections import Counter
import ctypes
import decimal as d
import difflib
from pathlib import Path

from transcendental import DOWN, UP, Real, endpoint, lib, set_decimal

REGISTER = Path("crates/numkit/tests/support/stress.tsv")
HEADER = ("case", "op", "prec", "emax", "emin", "mode", "clamp", "arguments",
          "numkit", "decNumber", "libmpdec", "difference", "disposition", "rule")
D = d.Decimal


def outcome(c, value):
    return [str(value), sorted(k.__name__.upper() for k, v in c.flags.items() if v)]


def directed(c, op, x):
    """Independent monotone MPFR bounds, followed by GDA half-even rounding."""
    pair = []
    for rounding in (DOWN, UP):
        a = Real()
        lib.mpfr_init2(ctypes.byref(a), 22000)
        try:
            set_decimal(a, x, rounding)
            bound = endpoint("log" if op == "ln" else op, a, rounding)
        finally:
            lib.mpfr_clear(ctypes.byref(a))
        c.clear_flags()
        pair.append(outcome(c, c.create_decimal(bound)))
    if pair[0] != pair[1]:
        raise ArithmeticError("MPFR bounds do not decide the destination")
    return pair[0]


def decide(op, c, args):
    """Return (rule, expected result and flags). Only the listed domains apply."""
    x = args[0]
    tiny = c.Etiny()
    nans = [n for n in args if n.is_nan()]
    if nans:
        n = next((v for v in nans if v.is_snan()), nans[0])
        width = c.prec - c.clamp
        digits = n.as_tuple().digits[-width:] if width else ()
        value = D((n.is_signed(), digits, 'n'))
        return "payload", [str(value), ["INVALIDOPERATION"] if n.is_snan() else []]

    if op == "nexttoward" and c.prec == 1 and x.copy_abs() == D(f"1e{tiny}"):
        if (x > 0 and args[1] < x) or (x < 0 and args[1] > x):
            z = D((x.is_signed(), (0,), tiny))
            return "next-zero", [str(z), ["CLAMPED", "INEXACT", "ROUNDED", "SUBNORMAL", "UNDERFLOW"]]

    if op in ("remainder", "remaindernear") and x.is_zero() and args[1].is_finite() and args[1]:
        preferred = min(v.as_tuple().exponent for v in args)
        bounded = max(tiny, min(c.Etop() if c.clamp else c.Emax, preferred))
        if preferred != bounded:
            return "zero-quantum", [str(D((x.is_signed(), (0,), bounded))), ["CLAMPED"]]

    if op in ("tointegral", "tointegralx") and x.is_finite() and x.as_tuple().exponent < 0:
        # Quantize to exponent zero without destination precision or encoding limits.
        wide = d.Context(prec=2000, Emin=-9999, Emax=9999, rounding=c.rounding)
        z = wide.quantize(x, D(1))
        if op == "tointegral":
            wide.clear_flags()
        return "integer", outcome(wide, z)

    if op in ("exp", "ln", "log10", "squareroot"):
        c.rounding = d.ROUND_HALF_EVEN
        # exp(-3n) < 10^-n, well below half of the smallest subnormal.
        if op == "exp" and x.is_finite() and x < 3 * (tiny - 1):
            return "exp-tiny", [str(D((0, (0,), tiny))),
                                ["CLAMPED", "INEXACT", "ROUNDED", "SUBNORMAL", "UNDERFLOW"]]
        if op == "log10" and x == D(f"1e{x.adjusted()}"):
            return "log-ten", outcome(c, c.create_decimal(x.adjusted()))
        return "directed-" + op, directed(c, "sqrt" if op == "squareroot" else op, x)

    # Exact intermediate arithmetic, including all digits of exponent gaps.
    wide = d.Context(prec=5000, Emin=-99999, Emax=99999)
    wide.traps[d.Inexact] = True
    if op in ("add", "subtract", "fma"):
        exact = getattr(wide, op)(*args)
        return "single-round", outcome(c, c.create_decimal(exact))
    if op == "power" and x.is_finite() and x:
        y = args[1]
        if y == D("0.5"):
            root = wide.sqrt(x)
            if wide.multiply(root, root) != x or not c.Emin <= root.adjusted() <= c.Emax:
                raise ArithmeticError("not an exact normal square root")
            quantum = D(f"1e{root.adjusted() - c.prec + 1}")
            value = wide.quantize(root, quantum)
            return "half-power", [str(value), ["INEXACT", "ROUNDED"]]
        if y in range(-9, 10):
            product = D(1)
            for _ in range(abs(int(y))):
                product = wide.multiply(product, x)
            z = c.divide(D(1), product) if y < 0 else c.create_decimal(product)
            return "integer-power", outcome(c, z)
    raise ArithmeticError("outside reviewed domain")


def review(records):
    rows = []
    for op, group in records.items():
        for case in group:
            index, p, e, lo, mode, clamp, inputs, oracle, rust, python, change, side = case
            c = d.Context(prec=p, Emax=e, Emin=lo, clamp=clamp, traps=[],
                          rounding=getattr(d, "ROUND_" + mode.upper()))
            try:
                rule, expected = decide(op, c, list(map(D, inputs)))
            except ArithmeticError as error:
                raise ValueError(f"{index}: unresolved: {error}") from error
            # Compare the original Rust diagnostic names, including each detailed
            # invalid condition. Python coalesces some of those for voting.
            if expected != [rust[0], sorted(flag.replace("_", "") for flag in rust[1])]:
                raise ValueError(f"{index}: {rule} expected {expected}, got {rust}")
            disposition = "reference"
            if (rule in ("half-power", "payload", "integer", "log-ten", "directed-exp", "directed-ln")
                    or (rule == "integer-power" and "INEXACT" in rust[1] and "OVERFLOW" not in rust[1])):
                disposition = "semantic"
            rows.append([index, op, p, e, lo, mode, clamp, " ".join(inputs),
                         *[" ".join([v, *flags]) for v, flags in (rust, oracle, python)],
                         change, disposition, rule])
    if not rows or len({r[0] for r in rows}) != len(rows):
        raise ValueError("empty or duplicate case inventory")
    rows.sort(key=lambda r: int(r[0][1:]))
    return rows


def render(rows):
    return "".join("\t".join(map(str, row)) + "\n" for row in [HEADER, *rows])


def check(records, report):
    rows = review(records)
    output = render(rows)
    Path(report + ".tsv").write_text(output)
    old = REGISTER.read_text()
    if old != output:
        print("".join(difflib.unified_diff(old.splitlines(True), output.splitlines(True), n=0)))
        raise ValueError("changed stress discrepancies, review each case")
    print("Reviewed stress cases", len(rows), dict(Counter(r[-1] for r in rows)))
