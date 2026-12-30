"""Join per-process markers and test status. Never sum overlapping test sets."""

import csv
from pathlib import Path
import subprocess
import sys

out = Path(sys.argv[1])
with (out / "tests.tsv").open() as f:
    statuses = {path: int(code) for code, path in csv.reader(f, delimiter="\t")}
with (out / "coverage.tsv").open() as f:
    decimal = {r["test"]: int(r["arithmetic"]) for r in csv.DictReader(f, delimiter="\t")}
if statuses.keys() != decimal.keys() or len(statuses) != 2247:
    raise SystemExit("incomplete FLINT 2.9.0 default suite")

# Check the actual linker result. Missing sites are legitimate (e.g. a
# library with no mpq_add reference). Residual imports bypassing a wrapper
# are not. Ignore statically defined names such as the wrappers themselves.
wrapped = set((out / "wrapped.txt").read_text().splitlines())
programs = ["libflint.so", *statuses]
for i in range(0, len(programs), 100):
    names = subprocess.check_output(["nm", "-Du", *programs[i:i+100]], text=True)
    unresolved = {line.split()[-1].split("@")[0] for line in names.splitlines() if line.strip()}
    if wrapped & unresolved:
        raise SystemExit(f"unwrapped imports: {sorted(wrapped & unresolved)}")

origins = ("flint", "driver")
markers = ("z_enter", "integer", "n_enter", "limbs", "q_enter", "rational", "reduce")
sites = [f"{site}.{op}" for site in origins for op in markers] + ["mpfr.entry", "mpfr.cleanup"]
rows = []
names = set()
for path, status in sorted(statuses.items()):
    trace = out / "events" / "-".join(Path(path).parts[1:])
    if trace in names:
        raise SystemExit(f"ambiguous trace name: {trace}")
    names.add(trace)
    events = set(trace.read_text().splitlines()) if trace.exists() else set()
    if events.difference(sites):
        raise SystemExit(f"unknown markers: {events.difference(sites)}")
    row = {"test": path, "status": status, "decimal": decimal[path]}
    row.update({name: int(name in events) for name in sites})
    for origin in origins:
        row[origin + ".int_any"] = row[origin + ".integer"] | row[origin + ".limbs"]
    for key in ("int_any", "rational", "reduce"):
        row[key] = row["flint." + key] | row["driver." + key]
    row["both"] = row["int_any"] & row["rational"]
    row["either"] = row["int_any"] | row["rational"]
    rows.append(row)

with (out / "combined.csv").open("w") as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)

for col in list(rows[0])[2:]:
    hits = [row for row in rows if row[col]]
    passed = sum(row["status"] == 0 for row in hits)
    print(f"{col}: {len(hits)} programs, {passed} passed, {len(hits) - passed} failed")
for row in rows:
    if row["flint.rational"]:
        print("libflint mpq arithmetic", row["test"])
if not all(any(row[col] for row in rows) for col in ("flint.int_any", "driver.rational", "decimal")):
    raise SystemExit("missing expected arithmetic coverage")
