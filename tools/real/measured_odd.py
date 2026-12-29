"""Check measured_odd.csv against directed GNU MPFR endpoints (libmpfr6).

Run with PYTHONPATH=tools. The input families determine monotonicity, finite
extrema, and partial domains independently of either implementation.
"""

from collections import Counter
import csv
import ctypes as c
import decimal as d
import sys

from transcendental import DOWN, UP, Real, lib, set_decimal


def cases(p):
    half = f"1e-{(p + 1) // 2}"
    third = f"1e-{(p + 2) // 3}"
    for label, value in [("half", half), ("third", third)]:
        yield label, value, value
        yield "neg_" + label, "-" + value, "-" + value
    yield "zero", "-" + half, half
    if p <= 100:
        yield "ordinary", "0.25", "0.5"
        yield "near", "1.57079632679489661", "1.570796326794896618"
        yield "pole", "1.57079632679489661", "1.57079632679489663"
        yield "wide", "-4", "4"


def verify(op, p, x, bound, direction):
    # These functions increase on each tested branch except for sine on the
    # right of pi/2. Check both enclosing inputs. None of their tiny binary
    # conversion intervals touches a pole or stationary point.
    value, result, limit = Real(), Real(), Real()
    for item in (value, result, limit):
        lib.mpfr_init2(c.byref(item), 8 * p + 256)
    try:
        # Round a reported lower bound up and an upper bound down. Passing
        # a comparison then establishes the inequality for the exact decimal.
        set_decimal(limit, bound, UP if direction == DOWN else DOWN)
        for mode in (DOWN, UP):
            set_decimal(value, x, mode)
            getattr(lib, "mpfr_" + op)(c.byref(result), c.byref(value), direction)
            if not lib.mpfr_number_p(c.byref(result)):
                raise ArithmeticError((op, x))
            cmp = lib.mpfr_cmp(c.byref(limit), c.byref(result))
            if (direction == DOWN and cmp > 0) or (direction == UP and cmp < 0):
                raise ValueError((op, p, x, bound, direction))
    finally:
        for item in (value, result, limit):
            lib.mpfr_clear(c.byref(item))


def check(row, p, case, a, b, op, path):
    key = [str(p), case, a, b, op, path]
    if [row[f] for f in ("p", "case", "a", "b", "op", "path")] != key:
        raise ValueError(f"expected {key}, found {row}")
    status = row["outcome"]
    crossing = op == "tan" and case in ("pole", "wide")
    if crossing:
        if path == "interval" and status == "Invalid":
            return None
        if path == "set" and case == "wide" and status == "entire":
            return None
        if path == "set" and case == "pole" and status == "split":
            # Negative ray ends at tan(b), positive ray starts at tan(a).
            if not d.Decimal(row["lo"]) < d.Decimal(row["hi"]):
                raise ValueError(row)
            verify(op, p, b, row["lo"], UP)
            verify(op, p, a, row["hi"], DOWN)
            return None
        raise ValueError(row)
    if status != "bounded":
        raise ValueError(row)
    lo, hi, width = (d.Decimal(row[k]) for k in ("lo", "hi", "width"))
    with d.localcontext(prec=4 * p + 200):
        if not lo <= hi or hi - lo != width:
            raise ValueError(row)
    # The wider interval includes both sine extrema, the short pole
    # interval includes exactly one, and all other ranges are monotone.
    if op == "sin" and case == "wide":
        if not lo <= -1 < 1 <= hi:
            raise ValueError(row)
    elif op == "sin" and case == "pole":
        if hi < 1:
            raise ValueError(row)
        for x in (a, b):
            verify(op, p, x, row["lo"], DOWN)
    else:
        verify(op, p, a, row["lo"], DOWN)
        verify(op, p, b, row["hi"], UP)
    return width


def main():
    rows = list(csv.DictReader(sys.stdin))
    grid = [16, 34, 70, 100]
    if any(row["p"] == "4096" for row in rows):
        grid.extend((1000, 4096))
    counts = Counter()
    it = iter(rows)
    print("p case op width_ratio set_ns interval_ns set_calls interval_calls set_peak interval_peak")
    for p in grid:
        for case, a, b in cases(p):
            for op in ("sin", "tan", "sinh", "tanh"):
                pair = (next(it), next(it))
                widths = []
                for row, path in zip(pair, ("set", "interval")):
                    widths.append(check(row, p, case, a, b, op, path))
                    counts[(path, row["outcome"])] += 1
                ratio = "-" if None in widths else f"{widths[0] / widths[1]:.6g}"
                print(p, case, op, ratio, *(r[k] for k in ("median_ns", "calls", "peak_bytes") for r in pair))
    if next(it, None) is not None:
        raise ValueError("unexpected rows")
    lib.mpfr_get_version.restype = c.c_char_p
    print("MPFR", lib.mpfr_get_version().decode(), len(rows), counts, file=sys.stderr)


def witnesses():
    """Exact dyadics trigger stopping indices 2 to 5 in both radices."""
    from interval_inverse import bounds

    for n, k in enumerate((27, 20, 13, 10), start=2):
        x = str(d.Decimal(5**k).scaleb(-k))
        for op in ("sin", "sinh", "tan", "tanh"):
            lo, hi = bounds(op, x)
            down = d.Context(prec=40, rounding=d.ROUND_FLOOR)
            up = d.Context(prec=40, rounding=d.ROUND_CEILING)
            print(n, k, op, down.create_decimal(lo), up.create_decimal(hi))


def poles():
    """Nearest binary64 neighbors on either side of the first tangent pole."""
    import struct
    from interval_inverse import bounds

    for bits in range(0x3FF921FB54442D17, 0x3FF921FB54442D1B):
        x = struct.unpack(">d", bits.to_bytes(8, "big"))[0]
        lo, hi = bounds("tan", str(d.Decimal.from_float(x)))
        down = d.Context(prec=90, rounding=d.ROUND_FLOOR)
        up = d.Context(prec=90, rounding=d.ROUND_CEILING)
        print(hex(bits)[2:], down.create_decimal(lo), up.create_decimal(hi))


if __name__ == "__main__":
    if sys.argv[1:] == ["--witnesses"]:
        witnesses()
    elif sys.argv[1:] == ["--poles"]:
        poles()
    else:
        main()
