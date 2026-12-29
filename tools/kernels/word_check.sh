#!/usr/bin/env bash
# Run from the repository root on Linux with Rust, Python and libmpfr.so.6.
set -euo pipefail
cargo build --release --locked --features alloc --lib -p numkit
lib="${CARGO_TARGET_DIR:-target}/release"
paths=()
while read -r dir; do
    paths+=("-Ldependency=$dir")
done < <(find "$lib" \( -name '*.rlib' -o -name '*.so' \) -printf '%h\n' | sort -u)
rustc --edition=2024 -Dwarnings -O "${paths[@]}" --extern "numkit=$lib/libnumkit.rlib" \
    tools/kernels/word_check.rs -o "$lib/word-check"
python3 tools/word_oracle.py | "$lib/word-check"
