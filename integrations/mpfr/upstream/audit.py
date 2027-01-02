"""Check direct dependencies of the actual test programs and count kernel use."""

from collections import Counter
from pathlib import Path
import re
import subprocess
import sys

out = Path(sys.argv[1])
results = {}
flint = out / "tests.tsv"
if flint.exists():
    for row in flint.read_text().splitlines():
        status, path = row.split("\t")
        results[Path(path).resolve()] = status == "0"
else:
    for trx in out.glob("*.trs"):
        candidates = [Path("tests/.libs") / ("lt-" + trx.stem),
                      Path("tests/.libs") / trx.stem, Path("tests") / trx.stem]
        path = next(p for p in candidates if p.is_file())
        results[path.resolve()] = ":test-result: PASS" in trx.read_text()
if not results:
    raise SystemExit("no upstream tests recorded")

# The native backend deliberately uses the rebuilt libmpfr.so.6.
# run.sh checks the resolved library and its numkit dependency.
programs = [] if sys.argv[2:] == ["native"] else list(results)
for start in range(0, len(programs), 100):
    group = programs[start:start + 100]
    deps = subprocess.check_output(["readelf", "-dW", *group], text=True)
    if re.search(r"NEEDED.*\[libmpfr\.so", deps):
        raise SystemExit("test linked to system MPFR")

calls = {Path(line).resolve() for line in (out / "arithmetic.txt").read_text().splitlines()}
if not calls & results.keys():
    raise SystemExit("no upstream test reached numkit arithmetic")
counts = Counter((path in calls, passed) for path, passed in results.items())
for called in (True, False):
    print(f"numkit arithmetic recorded={called}: "
          f"{counts[called, True]} passed, {counts[called, False]} failed")
with (out / "coverage.tsv").open("w") as report:
    print("test", "passed", "arithmetic", sep="\t", file=report)
    for path, passed in sorted(results.items()):
        print(path.relative_to(Path.cwd()), int(passed), int(path in calls),
              sep="\t", file=report)
