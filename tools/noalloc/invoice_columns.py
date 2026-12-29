"""Summarize five runs of the nullable invoice example on the current host."""

import argparse
import csv
from itertools import product
from math import isfinite
import os
from pathlib import Path
from statistics import median
from struct import calcsize
from subprocess import check_output

CASES = list(product((32, 64, 128), (257, 65549), ("Dense", "Scattered", "Clustered")))
PATHS = ("Scalar", "Runs", "Compact")


def collect(executable):
    rows = []
    for process in range(5):
        load = os.getloadavg()[0] if hasattr(os, "getloadavg") else None
        output = check_output([executable], text=True)
        for row in csv.DictReader(output.splitlines()):
            rows.append(dict(process=process, load=load, **row))
    return rows


def summarize(rows):
    times = {}
    word = calcsize("P")
    for row in rows:
        bits, n = int(row["bits"]), int(row["rows"])
        mask, path = row["mask"], row["path"]
        key = bits, n, mask, int(row["process"]), int(row["trial"]), path
        valid = n if mask == "Dense" else n - n // 8
        # Each worker owns exactly one output, plus up to three typed
        # columns and two arrays of string slices (pointer, length).
        storage = 24*n + word*(n+1)
        if path != "Scalar":
            storage += 3*n*(bits//8)
        if path == "Compact":
            storage += 4*word*n
        elapsed = float(row["ns_per_row"])
        if (key in times or not isfinite(elapsed) or elapsed <= 0
                or int(row["valid"]) != valid or int(row["bytes"]) != storage
                or int(row["repeats"]) != (32768+n-1)//n):
            raise ValueError(row)
        times[key] = elapsed
    if len(times) != len(CASES) * 5 * 3 * len(PATHS):
        raise ValueError("incomplete sample")

    loads = [r["load"] for r in rows if r["load"] is not None]
    if loads:
        print(f"One-minute load at launch {min(loads):.2f}–{max(loads):.2f}")
    print("| Bits | Rows | Mask | Scalar | Runs | Compact | Runs / scalar | Compact / scalar | Compact / runs |")
    print("| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |")
    for bits, n, mask in CASES:
        samples = []
        for process in range(5):
            trials = []
            for trial in range(3):
                a, b, c = [times[bits, n, mask, process, trial, p] for p in PATHS]
                trials.append((1000/a, 1000/b, 1000/c, b/a, c/a, c/b))
            samples.append([median(column) for column in zip(*trials)])
        columns = list(zip(*samples))
        ratios = []
        for column in columns[3:]:
            ratios.append(f"{median(column):.2f} ({min(column):.2f}–{max(column):.2f})")
        values = [f"{median(column):.2f}" for column in columns[:3]]
        print(f"| {bits} | {n:,} | {mask} | " + " | ".join(values + ratios) + " |")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--save", type=Path, help="write all raw trials to a new CSV file")
    args = parser.parse_args()
    rows = collect(args.executable.resolve())
    if args.save:
        with args.save.open("x", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    summarize(rows)


if __name__ == "__main__":
    main()
