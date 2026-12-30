"""Run all upstream FLINT test executables without stopping at first failure."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import subprocess
import sys

out = Path(sys.argv[1])
programs = sorted(p for p in Path("build").rglob("test/*")
                  if p.is_file() and os.access(p, os.X_OK))
if not programs:
    raise SystemExit("no FLINT test executables")


def test(path):
    try:
        result = subprocess.run([path.resolve()], cwd=path.relative_to("build").parents[1],
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=int(os.getenv("TEST_TIMEOUT", "300")))
        return result.returncode, result.stdout
    except subprocess.TimeoutExpired as error:
        return 124, error.stdout or b""


failures = 0
print(f"Running {len(programs)} FLINT tests", flush=True)
with ThreadPoolExecutor(max_workers=int(sys.argv[2])) as pool, (out / "tests.tsv").open("w") as log:
    for path, (status, output) in zip(programs, pool.map(test, programs)):
        print(status, path, sep="\t", file=log, flush=True)
        if status:
            failures += 1
            name = "-".join(path.parts[1:])
            (out / f"{name}.log").write_bytes(output[-16384:])
            print(f"FAIL {path} ({status}) {output[-450:]!r}", flush=True)
print(f"FLINT: {len(programs) - failures} passed, {failures} failed")
sys.exit(bool(failures))
