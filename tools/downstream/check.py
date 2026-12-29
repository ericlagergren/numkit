"""Run the isolated consumer and check the features Cargo resolves for numkit."""

import json
import subprocess
from pathlib import Path


HERE = Path(__file__).resolve().parent
CORE = ["--no-default-features"]
WIRE = {"large-dpd-tables", "num-traits", "serde"}
CASES = [
    (CORE, set()),
    ([], {"default"}),
    (CORE + ["--features", "large-dpd-tables"], {"large-dpd-tables"}),
    (CORE + ["--features", "num-traits"], {"num-traits"}),
    (CORE + ["--features", "serde"], {"serde"}),
    (CORE + ["--features", "wire"], WIRE),
    (CORE + ["--features", "alloc"], {"alloc"}),
    (CORE + ["--features", "alloc,serde"], {"alloc", "serde"}),
    (CORE + ["--features", "std"], {"alloc", "std"}),
    # The bounds fixture requests the default features and alloc itself.
    (CORE + ["--features", "real"], {"alloc", "default"}),
    (["--all-features"], WIRE | {"alloc", "default", "std"}),
]


def resolved(options):
    data = subprocess.check_output(
        ["cargo", "metadata", "--format-version", "1", "--locked", *options],
        cwd=HERE,
    )
    graph = json.loads(data)
    ids = {p["id"] for p in graph["packages"] if p["name"] == "numkit"}
    if len(ids) != 1:
        raise SystemExit(f"Expected one numkit dependency, found {sorted(ids)}")
    node = next(n for n in graph["resolve"]["nodes"] if n["id"] in ids)
    return set(node["features"])


def main():
    subprocess.run(["rustc", "--version"], cwd=HERE, check=True)
    subprocess.run(["cargo", "--version"], cwd=HERE, check=True)
    for options, expected in CASES:
        actual = resolved(options)
        label = " ".join(options) or "(consumer defaults)"
        if actual != expected:
            raise SystemExit(f"{label} resolved {sorted(actual)}, expected {sorted(expected)}")
        print(f"{label} -> numkit {sorted(actual)}", flush=True)
        subprocess.run(
            ["cargo", "test", "--locked", "--test", "consumer", *options],
            cwd=HERE,
            check=True,
        )


if __name__ == "__main__":
    main()
