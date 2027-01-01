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
    (CORE + ["--features", "json"], {"alloc", "serde", "serde_json"}),
    (CORE + ["--features", "std"], {"alloc", "std"}),
    (CORE + ["--features", "apd"], {"alloc", "apd"}),
    (CORE + ["--features", "apd,serde"], {"alloc", "apd", "serde"}),
    (CORE + ["--features", "apd,json"], {"alloc", "apd", "serde", "serde_json"}),
    # The bounds fixture requests the default features and real itself.
    (CORE + ["--features", "real"], {"alloc", "apb", "apd", "apr", "default", "real", "special", "stats"}),
    (["--all-features"], WIRE | {"alloc", "apb", "apd", "apr", "default", "real", "serde_json", "special", "stats", "std"}),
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
    features = set(node["features"])
    packages = {p["name"] for p in graph["packages"]}
    if features.isdisjoint({"apd", "apr"}):
        tree = subprocess.check_output(
            ["cargo", "tree", "--locked", "-e", "no-dev", "--prefix", "none", *options],
            cwd=HERE,
            text=True,
        )
        active = {line.split()[0] for line in tree.splitlines() if line}
        forbidden = {"num-bigint", "num-integer"}
        if "num-traits" not in features:
            forbidden.add("num-traits")
        unexpected = active & forbidden
        if unexpected:
            raise SystemExit(f"Unexpected arbitrary-precision deps {sorted(unexpected)} for features {sorted(features)}")
    if "serde_json" in features and "std" not in features:
        # Workspace dev-dependencies can enable std on the serializers.
        names = {p["id"]: p["name"] for p in graph["packages"]}
        for dep in graph["resolve"]["nodes"]:
            name = names[dep["id"]]
            if name in {"serde", "serde_core", "serde_json"} and "std" in dep["features"]:
                raise SystemExit(f"{name} unexpectedly enabled std in the JSON consumer")
    return features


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
