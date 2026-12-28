"""Reproduce long-chain widths and excesses with independent integer arithmetic."""

import csv
import sys
from fractions import Fraction


def fit(n, e, p, nearest=False):
    drop = max(0, n.bit_length() - p)
    q, r = divmod(n, 1 << drop)
    if nearest:
        q += 2 * r > 1 << drop or (2 * r == 1 << drop and q % 2)
    elif r:
        q += 1
    return q, e + drop


def update(center, radius, error, bits):
    def add(a, b):
        e = min(a[1], b[1])
        n = (a[0] << (a[1] - e)) + (b[0] << (b[1] - e))
        return fit(n, e, bits)

    m, e = fit(*center, bits)
    n, f = radius
    a = m, e - 40
    b = fit(2047 * n, f - 11, bits)
    c = n, f - 40
    return add(add(add(a, b), c), error)


def simulate(p):
    center = (1, 0)
    compact = full = (0, 0)
    for i in range(1, 4097):
        n, e = center[0] * 2047, center[1] - 11
        m, f = fit(n, e, p, nearest=True)
        exact = n == m << (f - e)
        error = (0, 0) if exact else (1, f + m.bit_length() - 1 - p)
        compact = update(center, compact, error, 30)
        full = update(center, full, error, p)
        center = m, f
        if i in (1024, 4096):
            yield i, center, compact, full


def expected(i, center, compact, full):
    def units(x):
        n, e = x
        return n << (40 * i + e)

    def width(n):
        return float(Fraction(n, 1 << (40 * i)))

    def ppm(a, b):
        return ((a - b) * 10**12 // b) / 10**6

    m, r, s = units(center), units(compact), units(full)
    t = (2047 << 29) + 1
    lo, hi = (t - 2)**i, t**i
    if not (m - r <= m - s <= lo <= hi <= m + s <= m + r):
        raise ValueError("invalid enclosure or radius ordering")
    a, b, exact = 2 * r, 2 * s, hi - lo
    return width(a), width(b), ppm(a, exact), ppm(b, exact), ppm(a, b)


def main():
    references = {}
    for p in (53, 128, 256, 512, 1024, 2048, 4096, 8192):
        for i, center, compact, full in simulate(p):
            references[i, p] = expected(i, center, compact, full)
    rows = csv.DictReader(sys.stdin)
    checked = {}
    for row in rows:
        key = int(row["steps"]), int(row["bits"])
        a, b, c, d, e = references[key]
        want = [f"{a:.12e}", f"{b:.12e}", f"{c:.6f}", f"{d:.6f}", f"{e:.6f}"]
        fields = ("compact_width", "full_width", "compact_excess_ppm",
                  "full_excess_ppm", "compact_vs_full_ppm")
        if [float(row[k]) for k in fields] != [float(v) for v in want]:
            raise ValueError((row, want))
        run = row.get("run", "1")
        if key in checked.setdefault(run, set()):
            raise ValueError("duplicate chain length and precision")
        checked[run].add(key)
    if not checked or any(keys != set(references) for keys in checked.values()):
        raise ValueError("missing chain length or precision")
    print(f"Verified {len(references)} width pairs and excesses in {len(checked)} runs")


if __name__ == "__main__":
    main()
