"""Generate linker wrappers for the Decimal arithmetic C API used by MPFR."""

from pathlib import Path
import re
import subprocess
import sys


def build(directory):
    integrations = Path(__file__).resolve().parents[2]
    # Trace the actual C API calls, including primitives used indirectly by
    # native algorithms. Ignore conversions, classification and memory handling.
    include = integrations / "capi/include"
    header = (include / "numkit.h").read_text()
    declarations = re.findall(
        r"(numkit_decimal_(?:log_gamma_)?result) (numkit_decimal_\w+)\(([^()]+)\);", header
    )
    source = ['#include "numkit.h"', '#include "trace.h"']
    wrappers = []
    for result_type, name, params in declarations:
        if "uint32_t precision" not in params:
            continue
        args = ", ".join(re.search(r"\w+$", p.strip())[0] for p in params.split(","))
        source.append(f"""
extern __typeof__({name}) __real_{name};
__attribute__((visibility("hidden")))
{result_type} __wrap_{name}({params}) {{
    {result_type} result = __real_{name}({args});
    TRACE("decimal.{name.removeprefix('numkit_decimal_')}");
    return result;
}}
""")
        wrappers.append("-Wl,--wrap=" + name)
    (directory / "decimal-trace.c").write_text("\n".join(source))
    obj = directory / "decimal-trace.o"
    subprocess.run(["cc", "-O2", "-fPIC", "-ffunction-sections", "-fdata-sections",
                    "-Wall", "-Wextra", "-Werror", "-I", include, "-I", integrations / "gmp",
                    "-c", directory / "decimal-trace.c", "-o", obj], check=True)
    return [str(obj), *wrappers]


if __name__ == "__main__":
    print(*build(Path.cwd()), sep="\n")
