#!/usr/bin/env bash
# Expose private kernels only in a disposable checkout.
set -euo pipefail
tree=$(mktemp -d)
trap 'rm -rf "$tree"' EXIT
git archive "${1:-HEAD}" | tar -x -C "$tree"
cat tools/kernels/rectangular.rs >> "$tree/crates/numkit/src/coeff/radix.rs"
cd "$tree"
cargo test --locked --release --lib --features alloc -p numkit rectangular_shapes -- --nocapture
