"""Match Verus --no-cheating diagnostics to reviewed exceptions.

Each trust.txt row names a source file, a required supporting check, and
the declaration. Verus still assumes the statements. The other checks
supply independent evidence, without proving their correspondence.
"""
import json
import os
from pathlib import Path
import subprocess

from proof_inventory import compare


SRC = Path("crates/numkit/src")
LAYOUT = SRC / "interchange/kernel/layout.rs"
# Rustc coalesces duplicate diagnostics within the same macro invocation.
LAYOUT_CALLS = (
    "layouts!(1, 7, 16: K32 32, K64 64);",
    "layouts!(2, 25, 34: K96 96, K128 128);",
    "layouts!(4, 70, 70: K256 256);",
)
EXCEPTION = "`external_body`/`assume_specification` not allowed with `--no-cheating`"


def inventory(rows, kani, verus, layout_test):
    support = {"kani:" + line.split()[1] for line in kani if line.startswith("both ")}
    support.update("verus:" + name for name in verus)
    calls = []
    for row in rows:
        filename, target, statement = row.split(maxsplit=2)
        if target == "entries_are_sound":
            if "axiom fn" in statement:
                calls.append("assert_" + statement.split("ensures ")[1])
        elif target not in support:
            raise ValueError(f"Missing supporting check {target}")
        for invocation in LAYOUT_CALLS if filename == str(LAYOUT) else ("",):
            yield filename, statement, invocation
    # Check that the exact test run by prove.sh exercises all five tuples.
    body = layout_test.split("fn entries_are_sound() {")[1].split("}")[0]
    if "".join(body.split()) != "".join(calls):
        raise ValueError("Layout test calls differ from the reviewed axioms")


def declaration(span):
    filename = os.path.normpath(span["file_name"])
    source = Path(filename).read_bytes()
    start, end = span["byte_start"], span["byte_end"]
    invocation = ""
    # For axioms and external functions rustc reports only the signature.
    # Include the postcondition or the complete body of the two small helpers.
    if source.startswith(b"pub(crate) axiom fn ", start):
        end = source.index(b";", start) + 1
    elif source.startswith(b"const fn ", start):
        marker = b"verus_verify(external_body))]"
        start = source.rindex(marker, 0, start) + len(marker)
        end = source.index(b"}", end) + 1
    elif filename == str(LAYOUT):
        invocation = " ".join(line["text"].strip() for line in span["expansion"]["span"]["text"])
    return filename, " ".join(source[start:end].decode().split()), invocation


def exceptions(root):
    cmd = ["verus", "--crate-type", "lib", str(root), "--edition=2024", "--no-cheating",
           "--triggers-mode", "silent", "--", "--error-format=json", "-D", "warnings"]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 1:
        raise ValueError(f"Expected trust diagnostics, got exit {result.returncode}: {result.stderr}")
    diagnostics = [json.loads(line) for line in result.stderr.splitlines()]
    summary = diagnostics.pop()
    count = len(diagnostics)
    ending = "error" if count == 1 else "errors"
    if summary["message"] != f"aborting due to {count} previous {ending}":
        raise ValueError(f"Incomplete Verus diagnostics: {summary['rendered']}")
    for diagnostic in diagnostics:
        if diagnostic["level"] != "error" or diagnostic["message"] != EXCEPTION:
            raise ValueError(diagnostic["rendered"])
        span, = diagnostic["spans"]
        yield declaration(span)


def reciprocals():
    # The full crate test compiles this block. Compile its dependencies and
    # the same anonymous const in isolation to exercise the final iteration
    # at each width without building a second copy of the workspace.
    source = (SRC / "interchange/reciprocal.rs").read_text()
    start = source.index("#[cfg(test)]\nconst _: () = {")
    source = "mod reciprocal {\n" + source[:source.index("\n};", start) + 3] + "\n}"
    cmd = ["rustc", "--edition=2024", "--cfg", "test", "--crate-type", "lib",
           "--emit=metadata=-", "-A", "dead_code", "-"]
    subprocess.run(cmd, input=source.encode(), stdout=subprocess.DEVNULL, check=True)
    faults = [
        ("t[k] = reciprocal(k as u32);", "t[k] = reciprocal(k as u32); t[34].multiplier = 0;",
         "(hi == x && lo == 0) || (hi == x - 1 && lo != 0 && lo.wrapping_neg() < d)"),
        ("let product = (t.multiplier >> 64) * d;",
         "let product = if k == 18 { 0 } else { (t.multiplier >> 64) * d };",
         "product <= x << 64 && (x << 64) - product < d"),
    ]
    for old, new, assertion in faults:
        if source.count(old) != 1:
            raise ValueError(f"No unique reciprocal mutation site for {old}")
        result = subprocess.run(cmd, input=source.replace(old, new).encode(), capture_output=True)
        expected = f"error[E0080]: evaluation panicked: assertion failed: {assertion}"
        errors = result.stderr.decode()
        if result.returncode != 1 or expected not in errors or errors.count("error[") != 1:
            raise ValueError(f"Expected {expected}, got {errors}")
        print(f"Const evaluation rejected {new!r}")


if __name__ == "__main__":
    expected = list(inventory(
        Path("proofs/trust.txt").read_text().splitlines(),
        Path("proofs/kani.txt").read_text().splitlines(),
        Path("proofs/verus.txt").read_text().splitlines(),
        LAYOUT.with_suffix("").joinpath("tests.rs").read_text(),
    ))
    compare("Verus trust", expected, list(exceptions("proofs/rounding.rs")))
    print(f"Checked {len(expected)} Verus trust diagnostics")
    reciprocals()
