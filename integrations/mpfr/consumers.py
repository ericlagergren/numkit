"""Compare selected upstream source files using real MPFR and the numkit adapter."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


root = Path(__file__).resolve().parent
build = Path(sys.argv[1]).resolve()
# Only fetch pinned, unmodified source files. No upstream build scripts run.
sources = {
    "mpc": (
        "NetBSD/src/a0acf24867f7aeb40fc1e1a21ec57e93d85067fd/external/lgpl3/mpc/dist/src",
        "mpc.h mpc-impl.h init2.c clear.c add.c sub.c conj.c neg.c",
    ),
    "mpfi": (
        "TeX-Live/texlive-source/b2d618c5cd93c059e5f97376d4704638d12ddfc3/libs/mpfi/mpfi-src/src",
        "mpfi.h mpfi-impl.h init2.c clear.c set.c add.c sub.c neg.c sqrt.c mul.c",
    ),
    "flint": (
        "flintlib/flint/e143df4b0f19d2f841e36234a12b69f48c4359b9",
        "fmpz/get_mpfr.c fmpq/get_mpfr.c",
    ),
}


def download(job):
    url, dest = job
    dest.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(["curl", "-fsSL", "--retry", "3", "--max-time", "45",
                    f"https://raw.githubusercontent.com/{url}", "-o", dest], check=True)


def run(work, files, shim):
    exe = work / ("numkit" if shim else "reference")
    flags = (["-I", root, "-I", root.parent / "capi/include", "-D__MPFR_H",
              "-L", build, f"-Wl,-rpath,{build}", "-lnumkit_mpfr"]
             if shim else ["-lmpfr"])
    subprocess.run(
        ["cc", "-std=c11", "-O2", "-Werror=implicit-function-declaration",
         "-I", work / "mpc", "-I", work / "mpfi", "-I/usr/include/flint",
         "-include", "mpfr.h", root / "consumers.c", *files, *flags,
         "-lgmp", "-lm", "-o", exe], check=True, cwd=work,
    )
    deps = subprocess.check_output(["ldd", exe], text=True)
    if (("libmpfr.so" in deps) == shim or ("libnumkit_mpfr.so" in deps) != shim
            or ("libnumkit_capi.so" in deps) != shim):
        raise SystemExit(f"unexpected dependencies: {deps}")
    return subprocess.check_output([exe], text=True, timeout=120).splitlines()


with TemporaryDirectory() as tmp:
    work = Path(tmp)
    jobs = [(f"{url}/{name}", work / project / name)
            for project, (url, names) in sources.items() for name in names.split()]
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(download, jobs))
    # The selected files need no optional features.
    (work / "mpc/config.h").write_text("#define HAVE_STDLIB_H 1\n")
    (work / "mpfi/mpfi_config.h").touch()
    files = [path for _, path in jobs if path.suffix == ".c"]
    reference = run(work, files, False)
    candidate = run(work, files, True)
    expected = {"mpc": 2640, "mpfi": 660, "flint": 1320}
    if Counter(line.split()[0] for line in reference) != expected:
        raise SystemExit("incomplete reference run")
    for line, (a, b) in enumerate(zip(reference, candidate, strict=True), 1):
        if a != b:
            raise SystemExit(f"line {line}: MPFR {a}, numkit {b}")
    for project, count in expected.items():
        print(f"{project}: {count} exact output records matched")
