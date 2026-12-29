"""Summarize one or more decoded_storage --blocks CSV files, one per process."""

import csv
import math
from statistics import median
import sys


CASES = [(name, passes) for name in ("Bid32", "Bid64", "Bid128") for passes in (1, 4, 16)]


def read(path):
    """Validate complete six-trial groups before computing any ratios."""
    groups = {key: {} for key in CASES}
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            key = row["format"], int(row["passes"])
            trial = int(row["trial"])
            width = int(key[0][3:]) // 8
            if int(row["rows"]) * width != 36 * 1024**2:
                raise ValueError(f"unexpected input size in {path}")
            if int(row["block_rows"]) * (2 * width) != 16 * 1024:
                raise ValueError(f"expected double-width decoded layout in {path}")
            if trial in groups[key]:
                raise ValueError(f"duplicate {key} trial {trial} in {path}")
            a, b, c = [float(row[f"{name}_ns"]) for name in ("packed", "full", "block")]
            if not all(math.isfinite(t) and t > 0 for t in (a, b, c)):
                raise ValueError(f"invalid timing in {path}")
            groups[key][trial] = (a, b, c, c/a, c/b)
    medians = {}
    for key, group in groups.items():
        if sorted(group) != list(range(6)):
            raise ValueError(f"incomplete {key} in {path}")
        medians[key] = tuple(map(median, zip(*group.values())))
    return medians


def spread(values):
    return f"{median(values):.2f} ({min(values):.2f}–{max(values):.2f})"


if __name__ == "__main__":
    runs = [read(path) for path in sys.argv[1:]]
    if not runs:
        sys.exit("usage: python3 storage_blocks.py process1.csv [process2.csv ...]")
    print("| Format | Passes | Packed | Full | Block | Block / packed | Block / full |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: |")
    for name, passes in CASES:
        a, b, c, packed, full = zip(*(r[name, passes] for r in runs))
        print(f"| {name} | {passes} | {median(a):.2f} | {median(b):.2f} | {median(c):.2f} "
              f"| {spread(packed)} | {spread(full)} |")
