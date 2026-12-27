# Comparing short decimal parsers on x86-64

The [scanner](../crates/numkit/src/simd/avx2.rs) uses AVX2 when the
[dispatcher](../crates/numkit/src/simd.rs) cannot select AVX-512 VBMI2.
It reads the first and last 16 bytes of a field with 16–32 bytes after
the sign. The reads may overlap. Both take their addresses from checked
16-byte subslices, including for unaligned input. A shuffle selects each
byte once and supplies the leading zeroes. The scanner validates the
digits, checks an optional exponent and removes a single point across
the 128-bit lane boundary before reusing the existing digit reduction.
For shorter or longer inputs, long exponents and malformed text the
scalar parser takes over. The field scanner does no rounding.

## Reproducing the comparison

Run the [timing test](../crates/numkit/src/simd/timings.rs) alone on
an x86-64 machine with AVX2. Use a generic target to keep detection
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
The table gives the median of five process medians, pinning each test
process to one virtual CPU with `taskset -c 4`. Replace 4 with an
available CPU when repeating this on Linux.

| Corpus | Scalar | AVX2 dispatch | VBMI2 dispatch |
| --- | ---: | ---: | ---: |
| Short fields | 20.69 | 20.48 | 15.20 |
| 8–15 bytes | 18.45 | 18.46 | 13.36 |
| 16–32 bytes, digits | 20.00 | 11.01 | 13.53 |
| 16–32 bytes, point | 26.03 | 12.31 | 13.42 |
| Mixed lengths | 26.72 | 18.84 | 17.09 |
| 16–32 bytes, exponent | 39.12 | 27.49 | 28.53 |

AVX2 dispatch leaves both shorter corpora on scalar code. The four
other corpora took less time with AVX2 than with scalar dispatch in
each of the five runs. This supports trying AVX2 for 16–32 bytes when
VBMI2 is unavailable. VBMI2 retains priority. This machine supports
both instruction sets, so the results do not establish performance
on older AVX2-only CPUs. Absolute times varied with host contention.
No timing threshold is part of the test.

## Correctness checks

The [scanner tests](../crates/numkit/src/simd/avx2.rs) run directly on
AVX2, including on machines that also support VBMI2. They exercise 32
alignments, all point positions, each possible byte in every position,
pairs of points, and signed and malformed exponents. The
[batch tests](../crates/numkit/tests/batch_parse.rs) compare encodings,
flags, the first error and the untouched output suffix with const parsing.
To exercise the AVX2 path through the public API on a compatible machine,
select only AVX2 and leave runtime detection off in the library.

```sh
RUSTFLAGS='-C target-feature=+avx2' cargo test --locked -p numkit --no-default-features --test batch_parse --test const_parse
```
