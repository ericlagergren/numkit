"""Release comparison including every certification retry and MPFR validation."""

import argparse
import csv
import decimal
import functools
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from certified_exp_burst import DOWN, UP, endpoint


def build():
    cmd = [
        "cargo", "test", "--locked", "--release", "--features", "alloc",
        "--lib", "--no-run", "--message-format=json-render-diagnostics",
    ]
    flags = os.environ.get("RUSTFLAGS", "") + " --cfg numkit_exp_bench"
    output = subprocess.check_output(cmd, env=dict(os.environ, RUSTFLAGS=flags), text=True)
    for row in map(json.loads, output.splitlines()):
        if row.get("executable") and row["target"]["name"] == "numkit":
            return row["executable"]
    raise RuntimeError("missing numkit unit test executable")


@functools.lru_cache(maxsize=8)
def reference(x, p):
    """Outward MPFR input, exp and decimal export, then both projections."""
    context = decimal.Context(prec=p, rounding=decimal.ROUND_HALF_EVEN)
    digits = p + 32
    value = decimal.Decimal(x)
    while True:
        a, b = (context.plus(endpoint(value, digits, d)) for d in (DOWN, UP))
        if a.as_tuple() == b.as_tuple():
            return a
        digits *= 2


def run(exe, method, p, x, timeout):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "result"
        env = dict(os.environ, NUMKIT_EXP=f"{method} {p} {x}", NUMKIT_EXP_OUT=str(path))
        try:
            out = subprocess.check_output(
                [exe, "--ignored", "--nocapture", "--test-threads=1", "measure_exp"],
                env=env, text=True, timeout=timeout,
            )
        except subprocess.TimeoutExpired:
            return [method, p, x] + [""] * 8 + [f"timeout after {timeout}s"]
        if "EXP," not in out:
            raise RuntimeError(out)
        fields = out.split("EXP,", 1)[1].splitlines()[0].split(",")
        if decimal.Decimal(path.read_text()).as_tuple() != reference(x, p).as_tuple():
            raise ArithmeticError(f"MPFR mismatch for {method}, {p}, {x}")
        return fields + ["verified"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", help="reuse a previously built measurement binary")
    parser.add_argument("--precisions", type=int, nargs="+", default=[10000, 100000, 1000000])
    parser.add_argument("--inputs", nargs="+", default=["0.7", "-0.7"])
    parser.add_argument("--methods", nargs="+", default=["control", "burst", "adaptive"],
                        choices=["control", "burst", "adaptive"])
    parser.add_argument("--timeout", type=float, default=7200)
    parser.add_argument("--repeat", type=int, default=1)
    args = parser.parse_args()
    exe = args.exe or build()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("method,p,x,attempts,last_w,peak_bytes,reduction_ns,series_ns,"
                    "reconstruction_ns,decision_and_other_ns,total_ns,mpfr".split(","))
    for p in args.precisions:
        for x in args.inputs:
            for i in range(args.repeat):
                methods = reversed(args.methods) if i % 2 else args.methods
                for method in methods:
                    writer.writerow(run(exe, method, p, x, args.timeout))
                    sys.stdout.flush()


if __name__ == "__main__":
    main()
