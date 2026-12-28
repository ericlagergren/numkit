#!/usr/bin/env bash
# Run from the repository root on GNU/Linux.
set -euo pipefail
: "${CPU:?Choose one available logical CPU}"
dir=tools/means
target="${CARGO_TARGET_DIR:-target}"
out="$target/means"
mkdir -p "$out"
python3 -B "$dir/references.py" > "$out/references.txt"
cargo +1.94.0 build --release --locked -p numkit --features alloc --lib
flags=(--edition=2024 -O -Dwarnings --extern "numkit=$target/release/libnumkit.rlib" "-Ldependency=$target/release/deps")
rustc +1.94.0 "${flags[@]}" "$dir/probe.rs" -o "$out/time"
rustc +1.94.0 "${flags[@]}" --cfg count "$dir/probe.rs" -o "$out/count"
{
    echo 'kind,run,precision,gap,mean,api,calls,elapsed_ns,allocations,peak_bytes,fingerprint'
    taskset -c "$CPU" "$out/count" 0 < "$out/references.txt"
    for i in {1..12}; do
        taskset -c "$CPU" "$out/time" "$i" < "$out/references.txt"
    done
} > "$out/samples.csv"
python3 -B "$dir/summary.py" "$out/samples.csv"
