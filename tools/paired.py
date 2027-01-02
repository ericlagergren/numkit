"""Run the same arithmetic workload on a PR and its base."""
import csv
import math
import random
from statistics import median
import subprocess
import sys


def read(output):
    rows = {}
    for line in output.splitlines():
        # The last field can include commas in a status mask.
        op, n, m, ns, result = line.split(",", 4)
        key = op, int(n), int(m)
        ns = float(ns)
        if (not op.strip() or not result.strip() or key in rows or min(key[1:]) < 0
                or not math.isfinite(ns) or ns <= 0):
            raise ValueError(f"invalid or duplicate sample: {line}")
        rows[key] = ns, result
    if not rows:
        raise ValueError("no benchmark samples")
    return rows


def compare(suite, base, head, output):
    rng = random.Random(0x172E if suite in {"mul", "divide", "inverse"} else 0x19AB)
    ratios = {}
    writer = csv.writer(output)
    writer.writerow(["op", "n", "m", "trial", "seed", "base_ns", "head_ns", "speedup"])
    for trial in range(20):
        seed = str(rng.randrange(1, 2**64))
        observations = [None, None]
        for i in (trial % 2, 1 - trial % 2):
            exe = (base, head)[i]
            observations[i] = read(subprocess.check_output([exe, suite, seed], text=True))
        a, b = observations
        if a.keys() != b.keys() or (trial and a.keys() != ratios.keys()):
            raise ValueError(f"workloads changed in trial {trial}, seed {seed}")
        for key, (before, digest) in a.items():
            after, actual = b[key]
            if actual != digest:
                raise ValueError(f"result changed for {key}, seed {seed}: {digest} vs {actual}")
            values = before, after, before / after
            ratios.setdefault(key, []).append(values)
            writer.writerow([*key, trial, seed, *values])
    print("operation,dividend_or_left,divisor_or_right,base_ns,head_ns,paired_speedup")
    for key, samples in ratios.items():
        before, after, ratio = map(median, zip(*samples))
        print(*key, before, after, f"{ratio:.3f}", sep=",")


if __name__ == "__main__":
    with open("paired.csv", "w", newline="") as out:
        compare(*sys.argv[1:], out)
