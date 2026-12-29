# AArch64 decimal scanner experiment

The [NEON scanner](../crates/numkit/src/interchange/neon.rs) builds only
in unit tests for little-endian AArch64 with NEON enabled. AArch64 library
builds keep the existing scalar parser. Native measurements are still
needed to decide whether to enable a vector path. A separate
[fixed-point product experiment](neon-products.md) checks an arithmetic
kernel on a mixture of scanner hits and fallback fields.

After an optional sign, the scanner accepts 16–32 bytes with at most one
decimal point and an optional exponent. The exponent starts with `e` or
`E`, followed by an optional sign and one to nine digits.
The scanner returns the sign, coefficient and quantum, preserving trailing
zeroes and negative zero. Any decline, including a longer but valid
exponent, falls back to the ordinary parser in the comparison.

## Why two blocks suffice

Checked 16-byte subslices from both ends require only byte alignment.
The single unsafe call enters a function with the NEON target feature,
which the module requires at compile time. The loads use array references
and safe intrinsics. A table lookup selects only the first block's prefix
outside the second block. Wrapped indices pad with zeroes.

After subtracting ASCII zero, any byte above nine needs classification.
The first such byte other than the optional point must start a valid
exponent. Removing that suffix shifts digits right by at most eleven
places. Digits before the point shift by one more, leaving at least four
digits. The low block selects from both registers so a shift across their
boundary keeps the correct order. Products and pairwise sums form groups
of two, four and eight digits, then scalar arithmetic joins all 32 digits
in a `u128`. The existing rounding code takes this exact coefficient.

## Correctness

Run on AArch64 or cross-compile for Linux with Rust 1.94 and QEMU user
mode. The following assumes `qemu-aarch64` on the path.

```sh
rustup target add --toolchain 1.94.0 aarch64-unknown-linux-musl
export CARGO_TARGET_AARCH64_UNKNOWN_LINUX_MUSL_LINKER=rust-lld
export CARGO_TARGET_AARCH64_UNKNOWN_LINUX_MUSL_RUNNER=qemu-aarch64
cargo +1.94.0 test --target aarch64-unknown-linux-musl --locked -p numkit \
  --no-default-features --lib interchange::neon
```

The [shared scanner cases](../crates/numkit/src/simd/blocks.rs) exercise
32 offsets, lengths 0–34, every point position, pairs of points, signed
and malformed exponents and all 256 byte values at each position in
widths 16–32 (104,448 single-byte substitutions). They call the scanner
directly so a fallback cannot hide a missed input.

The [comparison tests](../crates/numkit/src/interchange/neon/comparison.rs)
count hits and compare raw BID128 words, flags and errors to the general
parser in ten rounding modes. They also check BID32 on direct hits and
compare output buffers from both timing paths. For 0–7 and 64–71 rows
the tests check candidate prefix writes against `Bid128::batch_parse_round`,
including every first error position, untouched suffixes and a long run
of zeroes. QEMU can check these results but cannot establish native throughput.

## Native comparison

Run the ignored test alone on a little-endian AArch64 machine with NEON.
Record the CPU, OS, `rustc -Vv`, target flags and any affinity settings.
For repeated measurements run the command in 20 fresh processes and
retain the per-process results.

```sh
cargo +1.94.0 test --release --locked -p numkit --lib --no-default-features \
  interchange::neon::comparison::paired -- --ignored --exact --nocapture --test-threads=1
```

Each corpus cycles four fields across 1,025 rows. The scalar path calls
`Bid128::parse_round` per field. The candidate first tries NEON with the same
rounding and calls that scalar path on a miss. Both include ties-to-even
rounding and stores of every encoding and status or parse error. Inputs
and written buffers pass through `black_box`. Allocation, warmup and
comparison against const parsing occur outside each timed sample.

The test prints ten pairs of nanoseconds per row per corpus, alternating
which path runs first. Each sample lasts at least 10 ms. Compare paired
scalar/candidate ratios, including short, mixed and fallback controls.
Warm buffers and repeated fields favor the cache and branch prediction.
