# WebAssembly SIMD128 decimal parsing

Enable SIMD128 only for engines that support it. From the root of the
repository, with the `wasm32-unknown-unknown` target and Node installed,
run the [comparison script](../tools/wasm-parse/run.sh).

```sh
tools/wasm-parse/run.sh
```

The [scanner](../crates/numkit/src/simd_wasm.rs) reads one or two full
16-byte blocks after an optional sign. The compiler can use a vector load
for each fixed-size array. Subtracting the code for zero makes each ASCII
digit a number from 0 to 9. A lane mask identifies non-digits. A single
point shifts preceding digits right by one lane and inserts a zero in
the first lane. Each block then reduces pairs to two-digit values and
groups of four to values below 10,000. When the low block contains the
point, it contributes 15 digits to the coefficient. Otherwise it contributes
16. A second point, a letter or any other invalid byte sends the whole
input to the scalar path. The scanner never reads across a slice boundary.

The [test driver](../tools/wasm-parse/driver.rs) compares
`Bid128::parse_round` with `Bid128::const_parse_round` inside the same
module. Each test compares the entire interchange encoding and status or
the parse error. Inputs span lengths 0 through 40, sixteen starting
offsets, three sign choices, each ASCII byte at every position, pairs of
points and additional UTF-8 and special-value cases. Both paths use
nearest-even rounding after scanning.

The [Node runner](../tools/wasm-parse/run.mjs) times 100,000 parses per
batch inside WebAssembly. It alternates which path runs first, discards
two warm-up pairs, checks the output checksums and reports the median
of nine batches per path. The CSV speedup column is scalar time divided
by runtime time. The scalar comparator uses the constant-expression
parser in the same SIMD-enabled build. Node and browser engines can
optimize this code differently.

With Rust 1.101.0 and Node v24.22.3 on x86-64 Linux, three invocations
each passed 5,077,495 comparisons. The table gives the median of the
three reported speedups. Point positions count from zero.

| Bytes | Point | Scalar time / runtime time |
| --- | --- | --- |
| 16 | none | 1.11× |
| 16 | 13 | 1.88× |
| 32 | none | 1.80× |
| 32 | 29 | 1.66× |

The fallback has a cost. For example, eight digits without a point
gave a median ratio of 0.77× and 31 digits gave 0.92×. Results vary
with engine, CPU and workload. Benchmark representative lengths before
selecting SIMD128 for parsing.
