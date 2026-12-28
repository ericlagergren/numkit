# Sparse sum and dot product measurements

The [host example](../tools/noalloc/examples/sparse_reductions.rs)
measures the public `SparseSum` and `SparseDot` APIs. A call initializes
the state, applies every checked update, optionally merges 64-row shards
and rounds once. Shards include the last one-row group. The input holds
pairs so the sum reads the first value at the same stride as the dot
product. All cases use the default 32-position capacity.

Run from the repository root with a core-only numkit and a std host.
Use the same example file on each revision. To compare an earlier
checkout, copy the example to its `tools/noalloc/examples` directory
and repeat the command there.

```sh
cargo run --release --locked --manifest-path tools/noalloc/Cargo.toml --example sparse_reductions
```

## Inputs and checks

The generator starts at seed 17 on each profile. It uses 9 rows in a
single stream and 1,025 and 8,193 rows in single and merged streams.
Both operations check flags and the exact representation before timing.

| Profile | Input pairs and expected result |
| --- | --- |
| `near` | Scaled128 charges and credits at scales 0–4, with two-place multipliers. Check against integer totals at scales 4 and 6, rounded to cents with ties to even. |
| `gaps` | Scaled128 terms at both i32 extremes, −3,500, −1 and 3,500. Products double these exponents before cancellation. |
| `boundary` | Scaled128 coefficients immediately below, at and above 10¹⁹. Only those below the threshold use the small-coefficient path. |
| `wide` | Scaled128 values and multipliers close to the maximum 128-bit coefficient. |
| `wide256` | Scaled256 values and multipliers close to the maximum 256-bit coefficient. |
| `bid256` | Positive and negative BID256 terms with exponents spaced by 1,000. |

Except for `near`, each term in the first half has a later opposite
with the same multiplier. The last row leaves exactly 1.005. Runtime
scales request cents, giving 1.00 with rounded and inexact flags. BID256
retains 1.005 exactly at its original quantum. Even the wide controls
include the small final term.

A warmup covers the complete call with a counting allocator. The example
requires zero calls and zero additional peak requested heap bytes.
Input generation, checks and printing are outside the timed region.
Each of nine samples runs enough complete reductions for at least 8,192
rows. CSV times are the third, fifth and seventh sorted samples, in
nanoseconds per row. A process prints 60 cases.

## Sample comparison

Rust 1.100.1, LLVM 23.1.5, Linux x86-64, shared AMD EPYC 9V74 guest,
logical CPU 4. Both core libraries and the downstream example used
`rustc -O -Ctarget-cpu=x86-64` with the same locked dependencies.
The baseline was the unmodified library at 0483db72. A third build
tested a separate two-slot merge specialization. All six process
orders ran three times. Each case uses the median of 18 paired ratios
of baseline median time to changed median time. The first two numeric
columns summarize the five cases for that operation. The last columns
give the range of case medians and of median absolute deviations across
both operations. Larger ratios indicate faster reductions.

| Profile | Sum | Dot | Ratios | Ratio MAD |
| --- | ---: | ---: | ---: | ---: |
| near | 1.815 | 1.668 | 1.248–1.844 | 0.045–0.174 |
| gaps | 1.609 | 1.585 | 1.216–1.616 | 0.036–0.104 |
| boundary | 1.133 | 1.128 | 1.097–1.167 | 0.024–0.081 |
| wide | 1.001 | 1.006 | 0.985–1.018 | 0.021–0.049 |
| wide256 | 0.998 | 1.004 | 0.984–1.026 | 0.032–0.100 |
| bid256 | 1.719 | 1.601 | 1.258–1.771 | 0.031–0.208 |

For 8,193 `near` rows without sharding, the sum went from 48.85 to
26.42 ns per row and the dot product from 70.34 to 41.70. Full-width
results were close to parity. Other hosts and coefficient distributions
can give different timings.

## Storage and code size

Input payloads took 40, 72 and 64 bytes per pair for Scaled128,
Scaled256 and BID256 respectively. Every accumulator occupied 816
bytes, with two states live during a merge. Both builds passed the
[storage probe](../tools/kernels/probe.rs) dot lifecycle with a 64 KiB
thread stack. That is the first budget tried. Individual x86-64
prologues for push, merge and finish reserved 664, 280 and 1,176 bytes
in both binaries. The new alignment helper reserved 8 bytes. The
fallback retained the 200-byte single-column frame and 248-byte
block addition frame. These individual estimates exclude nested calls.

The example executable grew by 464 bytes of `.text` and 928 bytes of
`.rodata` from 348,545 and 66,724 bytes respectively. Splitting uses
the existing powers of ten. A separate two-slot merge grew `.text`
by 5,008 bytes. It was faster on some short-coefficient dot products
but slower for all three short-coefficient sum profiles. Keeping one
merge implementation limits linked code growth and preserves the
existing capacity checks.
