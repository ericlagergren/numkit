"""Relink a GNU release's own PIC objects with selected numkit kernels.

Use the object list from the original libtool shared link, including the
platform's assembly choices. Keep the native library for the control.
"""
from pathlib import Path
import os
import re
import shlex
import shutil
import subprocess
import sys

package, directory, target = sys.argv[1:]
if package not in ("mpfr", "gmp"):
    raise SystemExit("expected mpfr or gmp")
root = Path(directory).resolve()
lib = Path(target).resolve() / "release"
here = Path(__file__).resolve().parent
integrations = here.parents[1]
cwd = root / package
if package == "mpfr":
    cwd /= "src"
os.chdir(cwd)


def run(*cmd):
    subprocess.run(cmd, check=True)


def output(*cmd):
    return subprocess.check_output(cmd, text=True)


def symbols(obj):
    return {row.split()[-1] for row in output("nm", "-g", "--defined-only", obj).splitlines()
            if row.strip()}


log = (root / "logs" / (package + "-build")).read_text()
prefix = "libtool: link: "
command = next(shlex.split(line[len(prefix):]) for line in log.splitlines()
               if line.startswith(prefix) and " -shared " in line
               and f"-o .libs/lib{package}.so." in line)
objects = [item for item in command if item.endswith(".o")]
original = Path(command[command.index("-o") + 1])
backup = root / ("stock-" + original.name)
if not backup.exists():
    shutil.copy2(original, backup)
soname = re.search(r"SONAME.*\[(.*?)\]", output("readelf", "-d", backup))[1]
run("ld", "-r", "-o", "native.o", *objects)
native = symbols("native.o")
flags = ["cc", "-O2", "-g", "-fPIC", "-fwrapv", "-Wall", "-Wextra", "-Werror",
         "-ffunction-sections", "-fdata-sections", "-c", "-o", "bridge.o"]
if package == "mpfr":
    if "__gmpfr_flags" not in native or "TLS" not in next(
            line for line in output("readelf", "-Ws", backup).splitlines()
            if line.endswith(" __gmpfr_flags")):
        raise SystemExit("MPFR must use native TLS")
    run(*flags, "-DNUMKIT_MPFR_KERNELS", "-I", root / "install/include",
        "-I", integrations / "capi/include", integrations / "mpfr/upstream/adapter.c")
    # Retain native memory management, conversions, I/O, and all other
    # entry points. Private helpers must not replace the native ABI.
    names = """
        add sub mul div sqr sqrt sqrt_ui fma fms fmma fmms sum fmod
        add_d add_q add_si add_ui add_z sub_d sub_q sub_si sub_ui sub_z
        d_sub si_sub ui_sub z_sub mul_d mul_q mul_si mul_ui mul_z
        div_d div_q div_si div_ui div_z d_div si_div ui_div
        exp exp2 expm1 log log1p log2 log10 pow pow_si pow_ui pow_z
        sin cos tan sin_cos asin acos atan atan2 cot csc sec
        sinh cosh tanh sinh_cosh asinh acosh atanh coth csch sech
        agm hypot cbrt rootn_ui const_pi const_log2 const_euler const_catalan
    """
    selected = {"mpfr_" + name for name in names.split()}
    trace = output(sys.executable, integrations / "mpfr/upstream/decimal_trace.py").splitlines()
    deps = [*trace, "-lnumkit_capi", "-lgmp", "-lm"]
else:
    run(*flags, '-DORIGIN="gmp"', "-I", cwd, here.parent / "wrap.c")
    rename = {s: s.removeprefix("__wrap_") for s in symbols("bridge.o")
              if s.startswith("__wrap_")}
    Path("rename.txt").write_text("".join(f"{a} {b}\n" for a, b in rename.items()))
    run("objcopy", "--redefine-syms=rename.txt", "bridge.o")
    selected = set(rename.values())
    deps = ["-lnumkit_gmp", "-lm"]

missing = selected - (native & symbols("bridge.o"))
if missing:
    raise SystemExit(f"missing kernels: {sorted(missing)}")
manifest = root / "logs" / (package + "-kernels.txt")
manifest.write_text("".join(s + "\n" for s in sorted(selected)))
run("objcopy", "--keep-global-symbols=" + str(manifest), "bridge.o")
run("objcopy", "--weaken-symbols=" + str(manifest), "native.o")
# All normal symbol references resolve to the strong bridge definitions.
# No generated unsupported stubs enter these builds.
run("cc", "-shared", "-Wl,-z,defs,--gc-sections,-soname," + soname,
    "-o", "combined.so", "native.o", "bridge.o", "-L", lib, "-Wl,-rpath," + str(lib), *deps)
exports = {line.split()[-1] for line in output("nm", "-D", "--defined-only", "combined.so")
           .splitlines() if " T " in line}
if not selected <= exports:
    raise SystemExit(f"missing strong definitions: {selected - exports}")
if package == "mpfr":
    # Discarded bridge sections can contain unused imports. Report only the
    # hidden wrappers retained by --gc-sections in the actual test library.
    kernels = set(re.findall(r"\bt __wrap_numkit_decimal_(\w+)$",
                             output("nm", "combined.so"), re.MULTILINE))
    imports = set(re.findall(r"\bU numkit_decimal_(\w+)$",
                             output("nm", "-D", "combined.so"), re.MULTILINE))
    imports -= {"parse", "format", "free", "class", "is_negative"}
    if not kernels or imports != kernels:
        raise SystemExit(f"Decimal arithmetic trace mismatch: {sorted(imports ^ kernels)}")
    (root / "logs/decimal-kernels.txt").write_text("".join(k + "\n" for k in sorted(kernels)))
replacement = root / ("numkit-" + original.name)
os.replace("combined.so", replacement)
print(f"{package}: {len(selected)} numkit definitions in {replacement}")
