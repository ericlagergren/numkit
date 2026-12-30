"""Relink the MPFR 4.2.1 test suite against numkit without libmpfr.

Use the out-of-tree build from integrations/gmp/upstream/build.sh after
stock make check. The default target directory is ROOT/target. For example:

    python3 standalone.py ROOT OUT --tests tadd_ui tcos tlog
    python3 standalone.py ROOT FULL

OUT must be new. By default every upstream program must link and
pass for a zero exit code. See results.tsv and the individual logs.
"""

import argparse
import collections
import concurrent.futures
import os
from pathlib import Path
import re
import resource
import subprocess
import sys

from decimal_trace import build


# These upstream programs must exercise the corresponding Rust function
# even when setup or an independent cross-check invokes other operations.
REQUIRED = {"tadd_ui": "add", "tmul_ui": "mul", "tdiv_ui": "div"}
for op in ("gamma", "zeta", "log1p", "expm1", "atan", "tan", "sinh", "cosh", "tanh", "asinh", "acosh", "atanh"):
    REQUIRED["t" + op] = op

# Also check the longer tests when selected, without making them a
# prerequisite for the short workflow. A failed or unsupported program
# keeps its original result so the underlying problem stays visible.
EXPECTED = {
    "terandom_chisq": "log", "tnrandom_chisq": "log", "tgrandom": "log",
    **REQUIRED, "trootn_ui": "nth_root", "trec_sqrt": "recip_nth_root",
    "terandom": "log",
    "tcompound": "compound", "tremquo": "rem_near", "tfrac": "rem",
    "trint": "quantize", "tdot": "mul", "terf": "erf", "tdigamma": "digamma",
    "teint": "ei", "tai": "airy_ai", "tli2": "dilog", "tgamma_inc": "exp",
}
for op in ("log2p1", "log10p1", "exp2m1", "exp10m1"):
    EXPECTED["t" + op] = op
for op in ("sin", "cos", "tan", "asin", "acos", "atan", "atan2"):
    EXPECTED["t" + op + "u"] = op + "_u"
for kind in ("j", "y"):
    for order in ("0", "1", "n"):
        EXPECTED["t" + kind + order] = "bessel_" + kind


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--target-dir", type=Path)
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--tests", nargs="+")
    selection.add_argument("--subset", action="store_true", help="require the direct kernel subset")
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument("--timeout", type=int, default=300)
    args = parser.parse_args()
    if args.jobs < 1 or args.timeout < 1:
        parser.error("jobs and timeout must be positive")

    here = Path(__file__).resolve().parent
    root = args.root.resolve()
    out = args.out.resolve()
    lib = (args.target_dir or root / "target").resolve() / "release"
    tests = root / "mpfr/tests"
    if not (lib / "libnumkit_capi.so").is_file():
        parser.error(f"build the numkit C API in {lib} first")
    # Use the configured manifest, including tests with no matching .c name.
    manifest = subprocess.check_output(
        ["make", "-s", "--no-print-directory", "-f", "Makefile", "-f", "-", "list-tests"],
        cwd=tests, text=True, input="list-tests:\n\t@echo $(TESTS)\n"
              "\t@echo $(filter -DMPFR_WANT_FLOAT128%,$(DEFS))\n"
              "\t@echo $(and $(filter -DMPFR_WANT_DECIMAL_FLOATS%,$(DEFS)),"
              "$(filter -DDECIMAL_BID_FORMAT%,$(DEFS)),"
              "$(filter -DHAVE_DECIMAL128_IEEE_LITTLE_ENDIAN%,$(DEFS)))\n").splitlines()
    names = manifest[0].split()
    # The native header also checks the compiler's type and representation.
    native = ["-DNUMKIT_MPFR_FLOAT128"] if manifest[1].strip() else []
    if manifest[2].strip():
        native.append("-DNUMKIT_MPFR_DECIMAL")
    if not names or len(names) != len(set(names)):
        parser.error("expected a nonempty list of unique test programs")
    if args.subset:
        args.tests = list(REQUIRED)
    if args.tests:
        unknown = set(args.tests) - set(names)
        if unknown:
            parser.error(f"unknown tests: {sorted(unknown)}")
        names = list(dict.fromkeys(args.tests))

    out.mkdir()
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    env = dict(os.environ, DISPLAY="", MPFR_QUIET="1", LC_ALL="C",
               srcdir=str(root / "mpfr-4.2.1/tests"))
    for key in ("LD_PRELOAD", "LD_AUDIT", "LD_LIBRARY_PATH", "NUMKIT_TEST_TRACE"):
        env.pop(key, None)

    # Private cache layout and TLS depend on configure options. Use the
    # test suite's flags to compile our private layout helpers.
    cache = out / "standalone-cache.o"
    subprocess.run(
        ["make", "-s", "--no-print-directory", "-f", "Makefile", "-f", "-", "build-cache"],
        cwd=tests, text=True, check=True,
        env=dict(env, CACHE_SOURCE=str(here / "standalone-cache.c"), CACHE_OBJ=str(cache)),
        input='build-cache:\n\t$(CC) $(DEFS) $(AM_CPPFLAGS) $(CPPFLAGS) $(CFLAGS) '
              '-Wall -Wextra -Werror -c "$$CACHE_SOURCE" -o "$$CACHE_OBJ"\n')
    objects = [cache]
    for name in ("adapter", "standalone"):
        obj = out / (name + ".o")
        subprocess.run([
            "cc", "-std=gnu11", "-O2", "-g", "-fwrapv", "-Wall", "-Wextra", "-Werror",
            "-DNUMKIT_MPFR_STANDALONE", *native, "-I", root / "install/include",
            "-I", here / "../../capi/include", "-c", here / (name + ".c"), "-o", obj,
        ], check=True, env=env)
        objects.append(obj)

    link_args = [*objects, *build(out), "-L", lib, "-Wl,-rpath," + str(lib),
                 "-lnumkit_capi", "-lgmp", "-lm"]

    def run(name):
        exe = out / name
        trace = out / (name + ".trace")
        events = out / (name + ".events")
        with (out / (name + ".log")).open("w") as log:
            # Pull in test support only. Never add the MPFR implementation
            # archive, its internal objects, or generated unsupported stubs.
            link = subprocess.run([
                "cc", tests / (name + ".o"), tests / ".libs/libfrtests.a", *link_args, "-o", exe,
            ], env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            log.write(link.stdout)
            if link.returncode:
                symbols = sorted(set(re.findall(r"undefined reference to [`'](\w+)'", link.stdout)))
                return name, "link-error", "-", "-", ",".join(symbols)
            deps = subprocess.check_output(["ldd", exe], text=True, env=env)
            log.write(deps)
            log.flush()
            if ("libmpfr.so" in deps or "not found" in deps
                    or str(lib / "libnumkit_capi.so") not in deps):
                return name, "dependency-error", "-", "-", ""
            # The test objects have a relative SRCDIR compiled in.
            try:
                status = subprocess.run(
                    [exe], cwd=tests, env=dict(env, NUMKIT_TEST_TRACE=str(trace), NUMKIT_EVENTS=str(events)),
                    stdout=log, stderr=subprocess.STDOUT, timeout=args.timeout).returncode
            except subprocess.TimeoutExpired:
                result = "timeout"
            else:
                result = {0: "pass", 77: "skip", 86: "unsupported"}.get(status, f"fail({status})")
            calls = events.read_text().splitlines() if events.exists() else []
            kernels = sorted(c.removeprefix("decimal.") for c in calls)
            if result == "pass" and name in EXPECTED and EXPECTED[name] not in kernels:
                result = "missing-" + EXPECTED[name]
            return name, result, "yes" if trace.exists() else "no", ",".join(kernels), ""

    counts = collections.Counter()
    with (out / "results.tsv").open("w") as report:
        print("program", "result", "decimal_conversion", "rust_arithmetic", "unresolved", sep="\t", file=report)
        with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
            for row in pool.map(run, names):
                print(*row, sep="\t", file=report, flush=True)
                counts[row[1]] += 1
    print(f"{len(names)} programs", dict(counts), out / "results.tsv")
    # Exercise the standalone exponent limits separately from the upstream counts.
    regression = out / "regression"
    subprocess.run(["cc", "-std=gnu11", "-O2", "-Wall", "-Wextra", "-Werror",
                    "-DNUMKIT_MPFR_STANDALONE", *native, "-I", root / "install/include",
                    here / "regression.c", *link_args,
                    "-o", regression], check=True, env=env)
    subprocess.run([regression], check=True, timeout=args.timeout, env=env)
    return int(counts["pass"] != len(names))


if __name__ == "__main__":
    sys.exit(main())
