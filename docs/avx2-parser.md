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

The [scanner tests](../crates/numkit/src/simd/blocks.rs) call both
SSSE3 and AVX2 where supported, including on VBMI2 hosts. They exercise 32
alignments, all point positions, each possible byte in every position,
pairs of points, and signed and malformed exponents. The
[batch tests](../crates/numkit/tests/batch_parse.rs) compare encodings,
flags, the first error and the untouched output suffix with const parsing.
To exercise one path through the public API on a compatible machine,
start with the generic target, enable that feature and leave runtime
detection off in the library.

```sh
RUSTFLAGS='-C target-feature=+ssse3' cargo test --locked -p numkit --no-default-features --test batch_parse --test const_parse
RUSTFLAGS='-C target-feature=+avx2' cargo test --locked -p numkit --no-default-features --test batch_parse --test const_parse
```
