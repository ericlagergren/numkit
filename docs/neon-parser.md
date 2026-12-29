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

## Long integer zero prefixes

The [prefix tests](../crates/numkit/src/interchange/neon/prefix.rs)
compare a separate candidate for fields longer than 32 bytes after the
sign. It checks the prefix in 32-byte blocks and then checks the remaining
bytes individually. Every byte before the last 32 must be ASCII zero.
The NEON scanner must accept the final 32 bytes as an unsigned field.
This preserves the sign and every digit after the point. Discarding
leading integer zeros changes neither the coefficient nor the quantum.
Any point in the prefix, nonzero prefix digit or invalid tail causes a
decline. The ordinary parser handles those fields.

The tests require direct hits and compare the complete unrounded
coefficient, sign, exponent and sticky bit with the general parser.
They compare BID32 and BID128 encodings and flags in ten rounding modes,
including signed zero with an exponent, trailing zeros, ties, overflow
and underflow. They also check the first error and unchanged suffix in
BID64 batches with competing malformed fields and valid fallbacks.

On Rust 1.94.0 and QEMU 10.0.13, the AArch64 test binary passed all nine
scanner and comparison tests with `-cpu cortex-a72`. The build used the
generic CPU and `-Crelocation-model=static` for tracing. The three
prefix tests also passed with `-cpu max` at every SVE vector length from
16 through 256 bytes in steps of 16. To repeat, set `exe` to the unit
test executable reported by the cross-build above.

```sh
qemu-aarch64 -cpu cortex-a72 "$exe" interchange::neon --test-threads=1
for n in $(seq 1 16)
do
    qemu-aarch64 -cpu "max,sve-max-vq=$n,sve-default-vector-length=$((16*n))" \
        "$exe" interchange::neon::prefix --test-threads=1
done
```

QEMU instruction traces for the prefix tests showed the NEON two-table
lookup (`TBL`) at every setting. The binary uses the same NEON path
regardless of SVE availability. Native throughput remains unmeasured.

### SVE compiler experiment

A standalone probe compiled for AArch64 Linux musl with Rust 1.94.0,
LLVM 21.1.8, `+sve`, optimization level 2, static relocation and debug
assertions generated ordinary integer comparisons for the fixed blocks.
It passed at all 16 emulated vector lengths for inputs of 0–1,024 zeros
and a nonzero final byte at every nonempty length.

A different standalone probe combined bytewise XOR differences from
ASCII zero with a bitwise OR reduction. With the same compiler settings
it raised SIGSEGV on 1,024 ASCII zeros under QEMU with a 48-byte
vector length. The cause
remains unresolved. An experimental LLVM setting
(`-prefer-predicate-over-epilogue=predicate-dont-vectorize`) generated
a predicated loop with `WHILELO`, `LD1B` and `ORV`. That version passed
the same 0–1,024 byte sweep at all 16 lengths. The crate contains
neither the variable-length reduction nor a compiler setting for it.
The observation needs investigation on native SVE hardware before
considering that approach.

### Isolated predicated SVE probe

The [reduction](../tools/sve-prefix/kernel.rs) can be tested on stable
Rust without adding SVE to numkit. The [script](../tools/sve-prefix/check.sh)
builds numkit with no default features and compiles a generic AArch64
[driver](../tools/sve-prefix/check.rs). Only the separate reduction
library receives `+sve` and the experimental LLVM option
`-prefer-predicate-over-epilogue=predicate-dont-vectorize`. Do not apply
these flags to a whole build. The option is specific to this experiment
and may change with LLVM.

Run from the repository root on Linux with GNU `nm` and QEMU user mode.

```sh
rustup target add --toolchain 1.94.0 aarch64-unknown-linux-musl
out=$(mktemp -d)
QEMU_AARCH64=qemu-aarch64 tools/sve-prefix/check.sh "$out"
```

The driver chooses a scalar scan unless runtime detection reports SVE.
For a field longer than 33 bytes after the sign, it checks whether every
byte before the last 32 is ASCII zero. On a hit it retains the sign, one
integer zero and those 32 bytes. Retaining a zero allows a leading point
or exponent in the tail and prevents a suffix like `NaN` from becoming a
valid special value. All other fields pass through unchanged.

The byte checks cover lengths 0–1,024 with 32 starting offsets, nonzero
neighbors and a failing final byte at every nonempty length. They also
compare all 256 byte values at each position of a 257-byte field against
a scalar scan. The batch checks compare BID32, BID64 and BID128 words
and flags in ten rounding modes against the const parser on the original
fields. They include negative zero, exponents, ties, overflow, underflow,
mixed fallbacks, competing errors and unchanged output suffixes.

With Rust 1.94.0, LLVM 21.1.8 and QEMU 10.0.13 the checks passed on
Cortex-A72 and all 16 emulated SVE lengths from 16 to 256 bytes, including
48 bytes. The script saves assembly and traces filtered to the kernel's
address range. It requires `WHILELO`, `LD1B` and `ORV` in each SVE trace
and an empty trace on Cortex-A72. These checks leave the earlier compiler
observation unresolved. Native correctness and throughput remain untested.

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
