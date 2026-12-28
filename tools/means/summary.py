"""Validate checksums and summarize the recorded means benchmark."""

import csv
from collections import defaultdict
from pathlib import Path
from statistics import median
import sys

from references import N, rows


def fingerprints():
    expected = {}
    for row in rows():
        key = row[:3]
        v = expected.get(key, 0)
        for byte in " ".join(map(str, row)).encode("ascii"):
            v = ((v << 5) & (2**64-1) | v >> 59) ^ byte
        expected[key] = v
    return expected


def summarize(path):
    checks = fingerprints()
    cases = {(*key, api) for key in checks for api in ("context", "scaled", "fixed")
             if not (key[1] and api == "fixed")}
    samples = defaultdict(dict)
    memory = {}
    with path.open(newline="") as f:
        for line, r in enumerate(csv.DictReader(f), 2):
            key = int(r["precision"]), int(r["gap"]), r["mean"], r["api"]
            if key not in cases or int(r["fingerprint"]) != checks[key[:3]]:
                raise ValueError(f"bad case or reference fingerprint at line {line}")
            run, calls, ns, allocs, peak = (
                int(r[k]) for k in ("run", "calls", "elapsed_ns", "allocations", "peak_bytes"))
            if r["kind"] == "time":
                if (not 1 <= run <= 12 or run in samples[key] or ns <= 0 or allocs or peak or
                        calls != N * (2 if key[2] == "agm" else 128)):
                    raise ValueError(f"invalid timing data at line {line}")
                samples[key][run] = ns / calls
            elif r["kind"] == "count":
                if (run or ns or key in memory or calls != 2*N or min(allocs, peak) < 0 or
                        (key[3] != "context" and (allocs or peak))):
                    raise ValueError(f"invalid allocation data at line {line}")
                memory[key] = allocs / calls, peak
            else:
                raise ValueError(f"bad row type at line {line}")
    if set(samples) != cases or set(memory) != cases or any(len(v) != 12 for v in samples.values()):
        raise ValueError("incomplete sample set")
    print("digits gap mean api median_ns MAD_% min_ns max_ns allocations/call peak_bytes")
    for key in sorted(samples):
        times = samples[key].values()
        center = median(times)
        mad = median(abs(t-center) for t in times)
        allocs, peak = memory[key]
        print(*key, f"{center:.1f} {100*mad/center:.1f} {min(times):.1f} {max(times):.1f}"
              f" {allocs:.2f} {peak}")


if __name__ == "__main__":
    summarize(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("samples.csv"))
