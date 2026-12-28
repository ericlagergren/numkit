"""Compare decimal results from the public C API with a separate stock MPFR process."""

from collections import Counter
from decimal import Decimal
from pathlib import Path
import subprocess
import sys
import tempfile


def run(path, *args):
    source = Path(__file__).with_suffix(".c")
    subprocess.run(["cc", "-std=c11", "-Wall", "-Wextra", "-Werror", "-O2", source,
                    "-o", path, *args], check=True)
    deps = subprocess.check_output(["ldd", path], text=True)
    reference = path.name == "reference"
    if ("not found" in deps or ("libmpfr.so" in deps) != reference or
            ("libnumkit" in deps) == reference or
            (not reference and str(lib / "libnumkit_capi.so") not in deps)):
        raise SystemExit(f"Unexpected dependencies for {path}\n{deps}")
    return subprocess.check_output([path], text=True).splitlines()


lib = Path(sys.argv[1]).resolve()
include = Path(__file__).resolve().parents[2] / "capi/include"
with tempfile.TemporaryDirectory() as tmp:
    expected = run(Path(tmp) / "reference", "-DREFERENCE", "-lmpfr")
    actual = run(Path(tmp) / "candidate", "-I", include, "-L", lib,
                 f"-Wl,-rpath,{lib}", "-lnumkit_capi")

counts = Counter()
for a, b in zip(expected, actual, strict=True):
    case, want = a.rsplit(" ", 1)
    key, got = b.rsplit(" ", 1)
    if case != key or Decimal(want) != Decimal(got):
        raise SystemExit(f"Mismatch: expected {a}, got {b}")
    counts[case.split()[0]] += 1
if len(counts) != 12 or counts.total() != 1710:
    raise SystemExit(f"Incomplete direct coverage: {counts}")
print("Direct Decimal comparisons passed", dict(counts))
