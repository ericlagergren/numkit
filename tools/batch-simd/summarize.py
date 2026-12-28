"""Read benchmark totals. Report ns per call and paired time ratios."""

import csv
from pathlib import Path
from statistics import median
import sys


def summarize(paths):
    out = csv.writer(sys.stdout, lineterminator="\n")
    names = ["scalar", "public", "plain", "explicit"]
    ratios = [
        ("scalar", "public"),
        ("public", "plain"),
        ("public", "explicit"),
        ("plain", "explicit"),
    ]
    labels = [f"{a}/{b}" for a, b in ratios]
    out.writerow(
        ["file", "bits", "op", "n", "shift", "fail"]
        + [f"{name}_ns" for name in names]
        + [field for name in labels for field in (name, f"{name}_mad")]
    )
    corpus = None
    for path in paths:
        inputs = {}
        grouped = {}
        with path.open(newline="") as data:
            for row in csv.DictReader(data):
                case = tuple(row[k] for k in ("bits", "op", "n", "shift", "fail"))
                key = (case, row["seed"])
                if key in inputs:
                    raise ValueError(f"duplicate {key}")
                inputs[key] = row["input"], int(row["calls"])
                samples = grouped.setdefault(case, {name: [] for name in names})
                for name in names:
                    values = [int(x) for x in row[name + "_ns"].split()]
                    if len(values) != 20 or min(values) <= 0:
                        raise ValueError(f"invalid timings for {key}, {name}")
                    samples[name].extend(x / int(row["calls"]) for x in values)
        if len(grouped) != 52 or any(
            (case, seed) not in inputs for case in grouped for seed in ("17", "919")
        ) or len(inputs) != 104:
            raise ValueError(f"expected 52 cases with both seeds in {path}")
        if corpus is not None and corpus != inputs:
            raise ValueError(f"corpus or call counts differ for {path}")
        corpus = inputs
        for case, samples in grouped.items():
            result = [median(samples[k]) for k in names]
            for a, b in ratios:
                paired = [x / y for x, y in zip(samples[a], samples[b], strict=True)]
                mid = median(paired)
                result.extend((mid, median(abs(x - mid) for x in paired)))
            out.writerow([path.stem, *case, *(f"{x:.3f}" for x in result)])


if __name__ == "__main__":
    summarize(map(Path, sys.argv[1:]))
