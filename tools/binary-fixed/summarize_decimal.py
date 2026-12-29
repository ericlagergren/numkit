"""Check ten process medians per decimal conversion and reproduce the table."""

import csv
import pathlib
import statistics
import sys


def report(rows):
    runs = {}
    results = {}
    for row in rows:
        key = row["direction"], row["format"]
        counts = tuple(int(row[k]) for k in ("exact", "rounded", "overflow"))
        result = (*counts, float(row["max_error"]))
        if sum(counts) != 512 or results.setdefault(key, result) != result:
            raise ValueError(f"inconsistent results for {key}")
        process = int(row["process"])
        times = runs.setdefault(key, {})
        if process in times:
            raise ValueError(f"duplicate measurement for {key}, process {process}")
        times[process] = float(row["ns"])
    formats = ("Q64.32", "Q128.32", "Q128.96", "UQ64.32", "UQ128.32", "UQ128.96")
    if len(runs) != 2 * len(formats):
        raise ValueError("expected twelve conversions")
    for direction, label in (("from_decimal", "To Q"), ("to_decimal", "From Q")):
        for fmt in formats:
            key = direction, fmt
            if set(runs[key]) != set(range(1, 11)):
                raise ValueError(f"missing process for {key}")
            times = runs[key].values()
            ns = f"{statistics.median(times):.2f} ({min(times):.2f}–{max(times):.2f})"
            exact, rounded, overflow, error = results[key]
            print(f"| {label} | {fmt} | {ns} | {exact} | {rounded} | {overflow} | {error:.3g} |")


if __name__ == "__main__":
    path = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path(__file__).with_name("decimal.csv")
    with path.open(newline="", encoding="utf-8") as source:
        report(csv.DictReader(source))
