"""Account for every stock and relinked Automake test and its arithmetic markers."""

import csv
import re
import sys
from collections import Counter
from pathlib import Path

root = Path(sys.argv[1]).resolve()
logs = root / "logs"


def manifest(package, run):
    counts = Counter()
    for line in (logs / f"{package}-{run}").read_text(errors="replace").splitlines():
        match = re.match(r"^(PASS|FAIL|ERROR|SKIP|XFAIL|XPASS): (\S+)", line)
        if match:
            counts[match[2], match[1]] += 1
    return counts


def markers(path):
    return set(path.read_text().splitlines()) if path.exists() else set()


decimal = markers(logs / "decimal.txt")
kernels = sorted(markers(logs / "decimal-kernels.txt"))
missing = []
for package in ("gmp", "mpfr"):
    reference = manifest(package, "ref")
    current = manifest(package, "check")
    if not reference or sum(reference.values()) != sum(current.values()):
        raise SystemExit(f"{package}: missing tests or build error")
    rows = []
    for trx in sorted((root / package / "tests").rglob("*.trs")):
        test = trx.with_suffix("")
        result = trx.read_text().splitlines()[0].split()[-1]
        if not current[test.name, result]:
            raise SystemExit(f"{package}: unexpected or stale result {trx}")
        current[test.name, result] -= 1
        status = [s for (name, s), count in reference.items() if name == test.name and count]
        if len(status) != 1:
            raise SystemExit(f"{package}: ambiguous reference for {test}")
        reference[test.name, status[0]] -= 1
        lines = trx.with_suffix(".log").read_text(errors="replace").splitlines()
        code = re.search(r"exit status: (\d+)", lines[-1]) if lines else None
        detail = lines[0][:300] if lines and result == "FAIL" else ""
        source = "_".join(test.parent.relative_to(root).parts)
        seen = markers(logs / "events" / (source + "-" + test.name))
        row = dict(test=str(test.relative_to(root)), reference=status[0], result=result,
                   exit_code=code[1] if code else "", diagnostic=detail)
        if package == "gmp":
            for name in ("integer", "limbs", "rational", "reduce"):
                row[name] = int("gmp." + name in seen)
            hit = bool(row["integer"] or row["limbs"] or row["rational"])
        else:
            # A Decimal call can finish even when the conversion back to
            # binary fails. Keep these two measurements independent.
            for name in kernels:
                row["decimal_" + name] = int("decimal." + name in seen)
            hit = str(test) in decimal
        row["completed_arithmetic"] = int(hit)
        rows.append(row)
    if any(current.values()) or any(reference.values()):
        raise SystemExit(f"{package}: manifest mismatch")
    with (logs / f"{package}.csv").open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(package, len(rows), Counter(row["result"] for row in rows))
    print("with arithmetic", Counter(row["result"] for row in rows if row["completed_arithmetic"]))
    print("failure statuses", Counter(row["exit_code"] for row in rows if row["result"] == "FAIL"))
    if package == "mpfr":
        counts = {name: sum(row["decimal_" + name] for row in rows) for name in kernels}
        print("MPFR programs reaching each Decimal operation", counts)
        if not any(counts.values()):
            missing.append("mpfr Decimal operations")
    if not any(row["completed_arithmetic"] for row in rows):
        missing.append(package)

if missing:
    raise SystemExit(f"no upstream test reached numkit arithmetic: {', '.join(missing)}")
