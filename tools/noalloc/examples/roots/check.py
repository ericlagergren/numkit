"""Verify ball_cost --roots CSV files and combine the per-run medians."""

import csv
import statistics
import sys
from decimal import Decimal
from fractions import Fraction


def verify(row):
    """Use exact rationals on the printed inputs and outputs."""
    a, r, c, s, width = (
        Fraction(row[k])
        for k in (
            "input_center",
            "input_radius",
            "output_center",
            "output_radius",
            "width",
        )
    )
    assert r >= 0 and s >= 0 and width == 2 * s
    x, y = a - r, a + r
    lo, hi = c - s, c + s
    if row["op"] == "Square":
        assert lo <= x * x <= hi and lo <= y * y <= hi
        if x <= 0 <= y:
            assert lo <= 0 <= hi
    else:
        assert row["op"] == "Sqrt" and x >= 0
        assert lo <= 0 or lo * lo <= x
        assert hi >= 0 and hi * hi >= y
    if row["path"] in ("Direct", "Compact18") and x <= 0 <= y:
        assert lo == 0
    assert int(row["min_ns"]) <= int(row["median_ns"]) <= int(row["max_ns"])


def read(path):
    grouped = {}
    with open(path, newline="", encoding="utf-8") as source:
        for row in csv.DictReader(source):
            key = tuple(row[k] for k in ("case", "precision", "op", "path"))
            assert key not in grouped, key
            verify(row)
            grouped[key] = row
    assert len(grouped) == 700, path
    for (case, p, op, method), row in grouped.items():
        direct = grouped[case, p, op, "Direct"]
        for name in ("input_center", "input_radius"):
            assert row[name] == direct[name]
        if row["selection"] != "Native":
            for name in ("output_center", "output_radius"):
                assert row[name] == direct[name]
        if method == "BidBoth" and case in ("above", "floor", "below"):
            assert row["selection"] == "RetryBid"
        if method == "Compact18" and op == "Sqrt" and case in ("gap18", "gap34"):
            assert row["selection"] == "RetryDomain"
    return grouped


def main(files):
    if not __debug__ or not files:
        raise SystemExit("Run with python3 check.py roots-1.csv [roots-2.csv ...]")
    runs = [read(path) for path in files]
    writer = csv.writer(sys.stdout)
    writer.writerow(
        "case precision op path selection width calls peak_bytes median_ns low_ns high_ns".split()
    )
    for key, row in runs[0].items():
        for run in runs[1:]:
            for name, value in row.items():
                if not name.endswith("_ns"):
                    assert run[key][name] == value, (key, name)
        times = [int(run[key]["median_ns"]) for run in runs]
        width = Decimal(row["width"])
        writer.writerow(
            [
                *key,
                row["selection"],
                format(width, ".5E") if width else "0",
                row["calls"],
                row["peak_bytes"],
                statistics.median(times),
                min(times),
                max(times),
            ]
        )


if __name__ == "__main__":
    main(sys.argv[1:])
