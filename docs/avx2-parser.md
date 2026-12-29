# Comparing short decimal parsers on x86-64

The [dispatcher](../crates/numkit/src/simd.rs) prefers AVX-512 VBMI2,
then [AVX2](../crates/numkit/src/simd/avx2.rs), then
[SSSE3](../crates/numkit/src/simd/ssse3.rs). The latter two scanners
read the first and last 16 bytes of fields with 16–32 bytes after the
sign. The reads may overlap. Both take their addresses from checked
16-byte subslices, including for unaligned input. A shuffle selects each
byte once and supplies the leading zeroes. Both scanners check an optional
signed exponent of up to nine digits. Other widths, long exponents and
malformed text go to the scalar parser. The scanners do no rounding.

SSSE3 keeps the two blocks in separate 128-bit registers. Each digit
before a decimal point moves one extra byte when removing the exponent.
The combined shift is at most twelve bytes. A negative shuffle index
in the low block selects a digit from the high block. The corresponding
high-block shift pads with zeroes. Each group of four digits is at most
9,999, so packing into signed 16-bit words is exact with SSE2. The byte
shuffles and multiply-adds require SSSE3. This also covers processors
with SSE4.2 without requiring any SSE4 instructions.

## Reproducing the comparison

Run the [timing test](../crates/numkit/src/simd/timings.rs) alone on
an x86-64 machine with SSSE3. Use a generic target to keep detection
enabled. The test temporarily selects each supported kernel, including
scalar, in the same executable.

```sh
cargo test --release --locked -p numkit --lib simd::timings::batch_parse -- --ignored --exact --nocapture
```

Each sample calls `Bid128::batch_parse_round` with 1,025 rows cycling
through seven fields, including a final partial cycle. Timings include
dispatch, fallback, round-to-nearest ties-to-even and result stores.
Before timing each sample, the test compares every output encoding and
status with the const parser. The order rotates over nine samples of
at least 10 ms per kernel and corpus. The reported unit is median
nanoseconds per row. Repeated inputs and warm buffers favor the cache
and branch predictor.

## Local measurements

AMD EPYC 9V74 guest, Rust 1.101.0, LLVM 23.1.8, generic x86-64 target.
We pinned each test process to one virtual CPU with `taskset -c 4`.
Other builds ran concurrently on the shared machine. Replace 4 with
an available CPU when repeating this on Linux.

The table gives median nanoseconds per row over [20 process medians](ssse3-parser.csv).
The final column gives the median and range of scalar time divided by
SSSE3 time, pairing the two observations from each process.

| Corpus | Scalar | SSSE3 | AVX2 | VBMI2 | Scalar / SSSE3 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Short fields | 20.99 | 20.72 | 20.93 | 16.91 | 1.009 (0.956–1.213) |
| 8–15 bytes | 18.87 | 18.87 | 18.80 | 15.08 | 0.997 (0.959–1.031) |
| 16–32 bytes, digits | 21.87 | 13.99 | 13.28 | 15.33 | 1.565 (1.526–1.616) |
| 16–32 bytes, point | 26.46 | 16.34 | 14.02 | 15.26 | 1.614 (1.545–1.842) |
| Mixed lengths | 27.70 | 20.53 | 19.68 | 18.08 | 1.350 (1.241–1.389) |
| 16–32 bytes, exponent | 39.58 | 29.01 | 28.33 | 29.95 | 1.363 (1.190–1.419) |

SSSE3 and AVX2 leave both shorter corpora on scalar code. For these
controls, the median paired change from scalar to SSSE3 was within 1%
in either direction. SSSE3 took less time than scalar for all four
other corpora in every process. AVX2 had lower medians than SSSE3
for those four corpora. This supports trying SSSE3 for 16–32 bytes
when neither wider kernel is available.

The CPU supports all three vector kernels. This comparison isolates
dispatch choices in the same executable. It does not establish performance
on older CPUs or across compiler versions. No timing threshold is part
of the test.

## Correctness checks

The [scanner tests](../crates/numkit/src/simd/blocks.rs) call
SSSE3, the test-only SSE4.2 variant and AVX2 where supported, including
on VBMI2 hosts. They exercise 32 alignments, all point positions, each
possible byte in every position, pairs of points, and signed and
malformed exponents. The
[batch tests](../crates/numkit/tests/batch_parse.rs) compare encodings,
flags, the first error and the untouched output suffix with const parsing.
To exercise one path through the public API on a compatible machine,
start with the generic target, enable that feature and leave runtime
detection off in the library.

```sh
RUSTFLAGS='-C target-feature=+ssse3' cargo test --locked -p numkit --no-default-features --test batch_parse --test const_parse
RUSTFLAGS='-C target-feature=+avx2' cargo test --locked -p numkit --no-default-features --test batch_parse --test const_parse
```

## SSE4.2 range checks

The [test-only variant](../crates/numkit/src/simd/ssse3.rs) shares the
SSSE3 loads, shuffles, exponent logic and coefficient conversion. It
replaces the two digit checks with SSE4.2 `PCMPESTRM` instructions. Each
compares sixteen unsigned bytes with the inclusive range 0–9 and returns
a mask of bytes outside it. The lengths must be explicit because XOR
turns ASCII zero into a NUL byte, including the leading padding. Implicit
string lengths would stop at the first zero. The test checks support for
both SSSE3 and SSE4.2 before calling this variant. The library continues
to use the original SSSE3 check below AVX2.

Run the [timing test](#reproducing-the-comparison) with a generic target
to compare all supported kernels. It checks first failures on each
backend before measuring. Each 12-row BID64 batch has two malformed
fields. One contains a NUL and the other lacks exponent digits. The
first bad field moves through every position before the second error.
Successful fields include 15, 16, 17, 31, 32 and 33
bytes at 32 alignments, a long run of zeros, a signaling NaN, a rounding
tie and an overflow. For all ten rounding modes, the test checks the
first error and its row, compares the preceding encodings and flags with
const parsing and checks that the failing row and suffix retain their
original bits and flags.

The following run used the same six corpora, 1,025 rows and nine rotating
samples per backend in each of [20 processes](sse42-parser.csv). We used
Rust 1.94.0, LLVM 21.1.8 and generic x86-64 release flags, pinning each
process to CPU 3 of a shared AMD EPYC 9V74 guest. The one-minute load
average at process start ranged from 4.76 to 6.47. Times are medians of
the process medians in ns/row. The last column gives the median and
range of per-process SSE4.2 time divided by SSSE3 time.

| Corpus | Scalar | SSSE3 | SSE4.2 | AVX2 | VBMI2 | SSE4.2 / SSSE3 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Short fields | 28.18 | 28.41 | 30.11 | 28.63 | 25.59 | 1.020 (0.927–1.594) |
| 8–15 bytes | 26.91 | 25.69 | 26.57 | 25.88 | 23.15 | 1.014 (0.776–1.387) |
| 16–32 bytes, digits | 27.30 | 18.48 | 21.76 | 18.75 | 21.25 | 1.129 (0.951–1.826) |
| 16–32 bytes, point | 36.53 | 24.63 | 28.63 | 19.83 | 23.24 | 1.161 (1.043–1.607) |
| Mixed lengths | 35.59 | 30.18 | 30.80 | 28.23 | 28.43 | 1.059 (0.774–1.241) |
| 16–32 bytes, exponent | 51.20 | 41.66 | 46.09 | 39.31 | 37.75 | 1.084 (0.672–1.519) |

SSSE3 took less time in 18 of 20 runs for digits, all 20 for points and
16 each for mixed lengths and exponents. The two shorter controls use
the same scalar fallback on both paths and still show large variation.
Disassembly of this test binary shows two `PCMPESTRM` instructions and a
call to `finish` in `read_sse42`. LLVM inlined `finish` in the SSSE3 path.
These timings include that difference and all test dispatch overhead.
They give no reason to change dispatch on this host. Older SSE4.2-only
hardware remains unmeasured.
