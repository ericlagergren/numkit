"""Check paired raw measurements and print medians with process ranges."""

import csv
import pathlib
import statistics
import sys


def report(rows):
    samples = {}
    metadata = {}
    for row in rows:
        key = row["work"], row["format"]
        stamp = row["exact"], row["overflow"], row["max_error"], row["checksum"]
        if metadata.setdefault(key, stamp) != stamp:
            raise ValueError(f"inconsistent results for {key}")
        library = row["library"]
        process = int(row["process"])
        runs = samples.setdefault((key, library), {})
        if process in runs:
            raise ValueError(f"duplicate process {process} for {key} and {library}")
        runs[process] = float(row["ns"])
    if len(metadata) != 18 or len(samples) != 36:
        raise ValueError("expected 18 pairs")

    def timing(key, library):
        runs = samples[key, library]
        if set(runs) != set(range(1, 11)):
            raise ValueError(f"missing samples for {key} and {library}")
        ns = runs.values()
        return f"{statistics.median(ns):.2f} ({min(ns):.2f}–{max(ns):.2f})"

    for (work, fmt), (exact, overflow, error, _) in metadata.items():
        kit = timing((work, fmt), "numkit")
        peer = timing((work, fmt), "fixed")
        print(f"| {work} | {fmt} | {kit} | {peer} | {exact} | {overflow} | {float(error):.3g} |")


if __name__ == "__main__":
    path = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path(__file__).with_name("results.csv")
    with path.open(newline="", encoding="utf-8") as source:
        report(csv.DictReader(source))
