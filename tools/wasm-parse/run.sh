#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
target=wasm32-unknown-unknown
out="${CARGO_TARGET_DIR:-tools/noalloc/target}/$target/release/examples"
RUSTFLAGS="-Ctarget-feature=+simd128" cargo build --locked --release --target "$target" \
    --manifest-path tools/noalloc/Cargo.toml --example wasm_parse
node tools/wasm-parse/run.mjs "$out/wasm_parse.wasm"
