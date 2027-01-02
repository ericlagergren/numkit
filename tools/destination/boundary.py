"""Compare two release builds using the same coefficient probe."""
import csv
from pathlib import Path
from statistics import median
import subprocess
import sys
from tempfile import TemporaryDirectory


def build(release, output, count):
    flags = ["--cfg", "count"] if count else []
    deps = sorted({p.parent for p in release.rglob("lib*")
                   if p.suffix in {".rlib", ".so", ".dylib"}})
    subprocess.run([
        "rustc", "--edition=2024", "-O", "-Dwarnings", *flags,
        "--extern", f"numkit={release / 'libnumkit.rlib'}",
        *(f"-Ldependency={path}" for path in deps),
        Path(__file__).with_suffix(".rs"), "-o", output,
    ], check=True)


def run(exe):
    output = subprocess.check_output([exe], text=True)
    return dict(csv.reader(output.splitlines()))


def compare(base, candidate, tmp):
    times = [tmp / "base", tmp / "candidate"]
    counts = []
    for release, exe in zip([base, candidate], times):
        build(release, exe, True)
        counts.append(run(exe))
        build(release, exe, False)

    paired = {name: [] for name in counts[0]}
    for trial in range(12):
        results = {}
        for i in (0, 1) if trial % 2 == 0 else (1, 0):
            results[i] = run(times[i])
        for name, samples in paired.items():
            a, b = float(results[0][name]), float(results[1][name])
            samples.append((a, b, b / a))

    out = csv.writer(sys.stdout)
    out.writerow(["case", "base_calls_per_1000", "candidate_calls_per_1000",
                  "base_ns", "candidate_ns", "paired_change_pct", "slower_trials"])
    for name, samples in paired.items():
        a, b, ratio = map(median, zip(*samples))
        out.writerow([name, counts[0][name], counts[1][name],
                      f"{a:.2f}", f"{b:.2f}", f"{100 * (ratio - 1):+.1f}",
                      sum(b > a for a, b, _ in samples)])


if __name__ == "__main__":
    base, candidate = map(Path, sys.argv[1:])
    with TemporaryDirectory() as tmp:
        compare(base, candidate, Path(tmp))
