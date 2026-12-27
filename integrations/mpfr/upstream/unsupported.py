"""End the current test on unsupported entry points. Never synthesize a value.

Use Clang's declarations so the diagnostics have the actual calling convention,
including variadic functions. The generated source is private to the test build.
"""

import json
import re
import subprocess
import sys

defined = subprocess.check_output(["nm", "-g", "--defined-only", sys.argv[1]], text=True)
symbols = {line.split()[-1] for line in defined.splitlines() if line.strip()}
header = """
#include <stdint.h>
#include <stdarg.h>
#include <stdio.h>
#include <gmp.h>
#define MPFR_USE_NO_MACRO
#include <mpfr.h>
_Noreturn void unsupported(const char *);
"""
tree = json.loads(subprocess.check_output(
    ["clang", "-Xclang", "-ast-dump=json", "-fsyntax-only", "-x", "c", "-"],
    input=header, text=True))
print(header)
for node in tree["inner"]:
    name = node.get("name", "")
    if (node["kind"] != "FunctionDecl" or name in symbols
            or not re.fullmatch(r"(?:__g)?mpfr_\w+", name)):
        continue
    signature = node["type"]["qualType"].split(" __attribute__")[0]
    # Clang spells the adjusted x86-64 array parameter with a private tag.
    signature = signature.replace("struct __va_list_tag *", "va_list")
    result, args = signature.split("(", 1)
    print(f'#undef {name}')
    print(f'{result} {name}({args} {{ unsupported("{name}"); }}')
    symbols.add(name)
