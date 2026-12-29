"""Check published library columns against the nine raw rounds."""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

ROOT = Path("crates/comparison")
LIBRARIES = {"Decimal": "numkit", "Go": "go", "bigdecimal": "bigdecimal",
             "rust_decimal": "rust_decimal", "DotNetDecimal": "net", "`Fixed64<5>`": "fixed64"}


def check():
    samples = defaultdict(dict)
    with (ROOT / "samples.csv").open() as f:
        for row in csv.DictReader(f):
            # The archived run predates the numkit rename.
            library = "numkit" if row["library"] == "decimal" else row["library"]
            key = row["input"], row["op"], library
            trial, n, ns = (int(row[field]) for field in ("round", "iterations", "elapsed_ns"))
            if trial in samples[key] or min(n, ns) <= 0:
                raise ValueError(f"duplicate or nonpositive sample {key}")
            samples[key][trial] = ns / n

    table = (ROOT / "README.md").read_text().split("| Input | Op | ", 1)[1].split("\n\n", 1)[0]
    header, _, *body = table.splitlines()
    labels = header.removesuffix(" |").split(" | ")
    if set(labels) != LIBRARIES.keys() or len(labels) != len(LIBRARIES):
        raise ValueError("unexpected comparison columns")
    if len(samples) != 81:
        raise ValueError("expected 81 benchmark combinations")
    for line in body:
        workload, op, *cells = line.strip("| ").split(" | ")
        for label, cell in zip(labels, cells, strict=True):
            key = workload, op, LIBRARIES[label]
            rounds = samples.pop(key, None)
            if rounds is None and cell == "—":
                continue
            if not rounds or set(rounds) != set(range(9)) or f"{median(rounds.values()):.2f}" != cell:
                raise ValueError(f"wrong or incomplete median for {key}: {cell}")
    if samples:
        raise ValueError(f"missing rows for {list(samples)}")


if __name__ == "__main__":
    check()
