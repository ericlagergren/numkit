"""Run the numeric C suites with a call counter on every public entry point."""

from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory


root = Path(__file__).resolve().parents[1]
include = root / "include"
lib = Path(sys.argv[1]).resolve()
suites = {
    "abi": [],
    "bid": ["bid.txt", "elementary.txt"],
    "scaled": ["scaled.txt"],
    "decimal": ["decimal.txt"],
    "rational": [],
}


def counters():
    # Use the real prototypes, including struct returns. A wrapper records
    # a hit on entry even for calls made through a function pointer.
    header = (include / "numkit.h").read_text()
    signatures = re.findall(r"^(\w+ \*?)(numkit_\w+)\(([^;]*)\);", header, re.M)
    for result, name, params in signatures:
        args = ", ".join(re.findall(r"(\w+)\s*(?=,|$)", params))
        if params == "void":
            args = ""
        ret = "" if result.strip() == "void" else "return "
        yield name, f"""
{result}__real_{name}({params});
{result}__wrap_{name}({params}) {{
    static int hit;
    if (!hit) {{
        puts("called {name}");
        hit = 1;
    }}
    {ret}__real_{name}({args});
}}
"""


wrappers = dict(counters())
exports = subprocess.check_output(
    ["nm", "-D", "--defined-only", lib / "libnumkit_capi.so"], text=True
)
symbols = {line.split()[-1] for line in exports.splitlines()}
if not symbols or symbols != wrappers.keys():
    raise SystemExit(f"header/export mismatch: {symbols ^ wrappers.keys()}")

calls = set()
with TemporaryDirectory() as tmp:
    src = Path(tmp) / "trace.c"
    src.write_text('#include <stdio.h>\n#include "numkit.h"\n' + "".join(wrappers.values()))
    for suite, args in suites.items():
        exe = Path(tmp) / suite
        subprocess.run(
            ["cc", "-std=c11", "-Werror", "-DWITH_HANDLES", "-I", include, f"{suite}.c", src,
             *(f"-Wl,--wrap={name}" for name in wrappers),
             "-L", lib, f"-Wl,-rpath,{lib}", "-lnumkit_capi", "-o", exe],
            cwd=root / "tests/c", check=True,
        )
        out = subprocess.check_output([exe, *args], cwd=root / "tests/c", text=True)
        calls.update(re.findall(r"^called (numkit_\w+)$", out, re.M))

for family in sorted({s.split("_")[1] for s in symbols}):
    group = {s for s in symbols if s.startswith(f"numkit_{family}_")}
    print(f"{family}: {len(group & calls)}/{len(group)} functions called")
if calls != symbols:
    raise SystemExit(f"untested: {sorted(symbols - calls)}")
