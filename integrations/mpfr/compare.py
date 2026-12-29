"""Compare two builds of GNU awk. Run with paths to the two build directories."""

from pathlib import Path
import os
import random
import subprocess
import sys

reference, candidate = map(Path, sys.argv[1:])
env = dict(os.environ, GAWK_NO_MPFR_WARN="1", LC_ALL="C")


def check_suite(build):
    for executable in ("gawk", "extension/.libs/intdiv.so"):
        deps = subprocess.check_output(["ldd", build / executable], text=True)
        if build == candidate:
            if ("libmpfr." in deps or "libnumkit_capi.so" not in deps
                    or "libnumkit_mpfr.so" not in deps):
                raise SystemExit(f"wrong replacement dependencies: {deps}")
        elif "libmpfr.so" not in deps or "libnumkit_mpfr" in deps:
            raise SystemExit(f"wrong reference dependencies: {deps}")
    # gawk's Makefile ignores many cmp failures. Check residual output
    # files too, and fail if a feature check silently skips a test.
    log = subprocess.check_output(["make", "-C", build / "test", "mpfr-tests"],
                                  env=env, stderr=subprocess.STDOUT, text=True)
    cases = {line for line in log.splitlines() if line.startswith(("mpfr", "mpg"))}
    failed = [case for case in cases if (build / "test" / ("_" + case)).exists()]
    if len(cases) != 21 or failed or "ignored" in log:
        raise SystemExit(f"{build}: {failed}\n{log}")
    print(f"{build}: {len(cases)} upstream tests passed")


def run(build, precision, mode, program, data):
    return subprocess.check_output([build / "gawk", "-M", "-v", f"PREC={precision}",
                                    "-v", f"ROUNDMODE={mode}", program],
                                   env=env, input=data, text=True).splitlines()


def compare(precision, mode, program, data):
    left, right = (run(b, precision, mode, program, data) for b in (reference, candidate))
    if left != right:
        for i, (a, b) in enumerate(zip(left, right)):
            if a != b:
                print(precision, mode, i, a, b, sep="\n")
                break
        raise SystemExit("output mismatch")
    if len(left) != 12 * len(data.splitlines()):
        raise SystemExit("wrong number of results")
    return len(left)


for build in (reference, candidate):
    check_suite(build)

rng = random.Random(595)
rows = "".join(f"{rng.randrange(-1000, 1000)}.{rng.randrange(10000):04d} "
               f"{rng.randrange(1, 100)}.{rng.randrange(10000):04d}\n" for _ in range(40))
program = r'''{
    x = $1 + 0
    y = $2 + 0
    printf "%.60g\n%.60g\n%.60g\n%.60g\n%.60g\n", x+y, x-y, x*y, x/y, x%y
    printf "%.60g\n%.60g\n%.60g\n%.60g\n", x^3, sqrt(y), log(y), exp(x/1000)
    printf "%.60g\n%.60g\n%.60g\n", sin(x), cos(y), atan2(x,y)
}'''
total = 0
for bits in (24, 53, 113, 192):
    for mode in "NUDZA":
        total += compare(bits, mode, program, rows)
print(f"{total} formatted arithmetic results matched")
