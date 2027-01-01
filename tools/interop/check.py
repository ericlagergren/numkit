"""Check each PostgreSQL driver as an isolated downstream dependency."""

import json
import subprocess
from pathlib import Path


HERE = Path(__file__).resolve().parent
DRIVERS = {"diesel", "postgres-types", "sqlx"}
LIVE_DEPS = {"postgres", "tokio-postgres", "pq-sys", "tokio"}


def check(driver, host):
    options = ["--locked", "--no-default-features", "--features", driver]
    # Inspect only the native graph. For example, js-sys has a conditional
    # dependency on Tokio for Emscripten that is absent on Linux.
    graph = json.loads(subprocess.check_output([
        "cargo", "metadata", "--format-version", "1", "--filter-platform", host, *options,
    ], cwd=HERE))
    names = {p["id"]: p["name"] for p in graph["packages"]}
    packages = set(names.values())
    selected = packages & (DRIVERS | LIVE_DEPS)
    if selected != {driver}:
        raise SystemExit(f"{driver} resolved unexpected drivers or clients: {sorted(selected)}")
    tree = subprocess.check_output([
        "cargo", "tree", "-e", "no-dev", "--prefix", "none", "--target", host, *options,
    ], cwd=HERE, text=True)
    active = {line.split()[0] for line in tree.splitlines() if line}
    unexpected = active & {"num-bigint", "num-integer"}
    if unexpected:
        raise SystemExit(f"{driver} unexpectedly pulled in arbitrary-precision deps: {sorted(unexpected)}")
    nodes = [n for n in graph["resolve"]["nodes"] if names[n["id"]] == "numkit"]
    expected = {"std", "alloc", driver}
    if len(nodes) != 1 or set(nodes[0]["features"]) != expected:
        raise SystemExit(f"{driver} resolved numkit features {[n['features'] for n in nodes]}")
    print(f"{driver} -> numkit {sorted(expected)} on {host}", flush=True)
    subprocess.run(["cargo", "test", "--test", "minimal", *options], cwd=HERE, check=True)


def main():
    host = subprocess.check_output(["rustc", "--print", "host-tuple"], text=True).strip()
    for driver in sorted(DRIVERS):
        check(driver, host)


if __name__ == "__main__":
    main()
