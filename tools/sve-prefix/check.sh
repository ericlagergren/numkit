#!/usr/bin/env bash
# Build the ordinary library first. Restrict SVE and the experimental
# LLVM setting to a single, separately compiled reduction.
set -euo pipefail
cd "$(dirname "$0")/../.."
out=${1:?pass a scratch output directory}
mkdir -p "$out"
out=$(realpath "$out")
qemu=${QEMU_AARCH64:-qemu-aarch64}
target=aarch64-unknown-linux-musl
tool=tools/sve-prefix
rustc +1.94.0 -Vv
"$qemu" --version
CARGO_ENCODED_RUSTFLAGS= cargo +1.94.0 build --locked --release --target "$target" --target-dir "$out/target" \
    -p numkit --no-default-features
lib="$out/target/$target/release"
common=(--edition=2024 -Dwarnings --target "$target" -Copt-level=2 -Cdebug-assertions=yes
        -Crelocation-model=static -Clto=off -Cembed-bitcode=no -Ccodegen-units=1)
rustc +1.94.0 "${common[@]}" -Ctarget-feature=+sve \
    -Cllvm-args=-prefer-predicate-over-epilogue=predicate-dont-vectorize \
    --crate-type=rlib --crate-name=sve_prefix --emit=asm,link \
    --out-dir "$out" "$tool/kernel.rs"

# Fail closed if code generation no longer exhibits a predicated load
# and reduction. Inspect the same instructions in the runtime traces.
check_instructions() {
    for instruction in whilelo ld1b orv; do
        if ! grep -qw "$instruction" "$1"; then
            echo "Missing $instruction in $1" >&2
            exit 1
        fi
    done
}
check_instructions "$out/sve_prefix.s"
rustc +1.94.0 "${common[@]}" -Clinker=rust-lld \
    --extern "numkit=$lib/libnumkit.rlib" -L "dependency=$lib/deps" \
    -L "dependency=$out/target/release/deps" \
    --extern "sve_prefix=$out/libsve_prefix.rlib" -o "$out/check" "$tool/check.rs"

# Trace only this symbol so unrelated library code cannot satisfy a check.
read -r start size < <(nm -S --format=posix "$out/check" |
    awk '/sve_prefix.*ascii_zeros/ {print $3, $4}')
trace=(-d in_asm -dfilter "0x$start+0x$size")
"$qemu" -cpu cortex-a72 "${trace[@]}" -D "$out/scalar.trace" "$out/check" scalar
test ! -s "$out/scalar.trace"
for n in {1..16}; do
    width=$((16*n))
    log="$out/sve-$width.trace"
    echo "SVE vector length $width bytes"
    "$qemu" -cpu "max,sve-max-vq=$n,sve-default-vector-length=$width" \
        "${trace[@]}" -D "$log" "$out/check" sve
    check_instructions "$log"
done
