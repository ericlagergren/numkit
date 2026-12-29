# Choosing a binary fixed-point width

For quantities on the same 32-bit fractional grid, `Q128<32>` extends
the signed range from [−2³¹, 2³¹) to [−2⁹⁵, 2⁹⁵). In the examples here,
that extra range keeps all 256 large products in each mixed batch.
On the ordinary signed inputs it costs about 1.4× as much per product
and 2.2× as much per division as `Q64<32>` on this machine.

Use the extra bits for precision instead with `Q128<96>`. It keeps the
same integer range as `Q64<32>` and represents every in-range product
of two 32-bit fractional inputs exactly. In this sample the maximum
absolute division error drops from about 2.33 × 10⁻¹⁰ to 1.26 × 10⁻²⁹.
The median signed division cost rises from 4.60 to 34.26 ns. The same
range and precision choices apply to the unsigned versions, with one
more bit for the integer magnitude.

For [decimal conversion costs, errors and overflow](decimal.md), the same
six formats share input magnitudes in each direction. The comparison uses
nearest-even rounding and an independent integer reference.

## Reproduction

The benchmark uses a [standalone manifest](Cargo.toml) and [lockfile](Cargo.lock).
The peer library `fixed` 1.32.0 requires Rust 1.97 or newer. This tool
uses Rust 1.100.1. Numkit itself retains its Rust 1.94 minimum and runs
with core features here.

From the repository root on Linux, set the CPU number to an available
logical CPU and run the following in Bash.

```sh
set -eu
manifest=tools/binary-fixed/Cargo.toml
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$PWD/tools/binary-fixed/target}"
export CARGO_BUILD_JOBS=1 CARGO_INCREMENTAL=0
cargo +1.100.1 test --release --locked --manifest-path "$manifest"
cargo +1.100.1 build --release --locked --manifest-path "$manifest"
cpu=4
for run in {1..10}; do
    taskset -c "$cpu" "$CARGO_TARGET_DIR/release/binary-fixed-comparison" "$run"
done > "$CARGO_TARGET_DIR/measured.csv"
python3 -B tools/binary-fixed/summarize.py "$CARGO_TARGET_DIR/measured.csv"
```

The [summary script](summarize.py) without arguments checks the
[recorded process medians](results.csv), including the pairwise checksums,
and reproduces the table below.

## Matching the arithmetic

The [word tests](src/verify.rs) exercise signed and unsigned addition,
subtraction, multiplication, division and scale changes. Each format and
fractional width gets all pairs from nine raw boundary words plus 20,000
deterministic pairs. This gives 1,405,670 checks for the seven 64-bit
widths and 2,008,100 for the ten 128-bit widths. They include both
integer and fully fractional formats. We compare raw results and failures.
A `fixed` failure maps to `Range`, except for division with a zero divisor
which maps to `DivisionByZero`. To match its rounding, numkit uses
`Floor` for products and scale changes and `Down` for quotients.

The [timed cases](src/timing.rs) use 512 pairs of odd raw integers on
the grid with spacing 2⁻³². Magnitudes for ordinary multiplication and
division are in [8, 16) and [1/2, 1). The first input alternates signs
in signed formats. In `MixedMul` the first two pairs out of each four
have magnitudes in [2²⁰, 2²¹) and [2¹⁹, 2²⁰). Each such product overflows
both formats with only 32 integer bits, signed or unsigned.

Before timing, both implementations must match integer arithmetic on
all 9,216 inputs (512 pairs × 6 formats × 3 workloads). For raw input
integers a, b at scale 32 and output fractional width F, the exact
output word is `a × b × 2^F / 2^64` for multiplication and `a × 2^F / b`
for division. The product a × b fits 105 bits in magnitude. The reference
uses arbitrary precision for the shifted numerator. It checks the
rounded integer against the word range and verifies an error of less
than one raw unit before converting the absolute error to floating
point for the summary.

## Measurements

Each process warms up all six formats for each workload, then makes
12 paired measurements. Each measurement processes the 512 pairs
256 times. Format order rotates each round. The library that runs
first alternates by round and process. The timer includes loading
the operands, checking the operation, consuming its result and updating
a checksum. Every pass must agree with a checksum computed from the
integer reference. The [host allocation counter](../noalloc/src/counter.rs)
observed zero allocation calls for both libraries inside every measured
loop. Input generation, the integer reference, storage setup and
reporting are outside the measured region.

The run used an AMD EPYC 9V74 on x86-64 Linux and pinned each process
to CPU 4. Other builds shared the host. The one-minute load averages
at the beginning and end were 4.27 and 4.33. The table gives medians
of ten process medians in nanoseconds per operation with the minimum
and maximum process medians in parentheses. Small differences can fall
within the variation. Timings for rejected products include the error
path. The checked arithmetic, input distribution, host and compiler
all affect the results.

In this table `Q128.96` means `Q128<96>` and the matching
`fixed::FixedI128<U96>`. Exact and overflow counts are per 512 pairs.
Maximum absolute error excludes overflow. All three columns describing
results are identical for the two libraries.

| Work | Format | numkit (ns) | fixed (ns) | Exact | Overflow | Max error |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Mul | Q64.32 | 4.86 (4.80–5.34) | 5.27 (5.16–5.72) | 0 | 0 | 2.33e-10 |
| Mul | Q128.32 | 6.73 (6.65–7.37) | 5.68 (5.66–6.97) | 0 | 0 | 2.33e-10 |
| Mul | Q128.96 | 6.61 (6.55–8.20) | 5.40 (5.31–6.56) | 512 | 0 | 0 |
| Mul | UQ64.32 | 2.28 (2.25–2.46) | 2.93 (2.87–3.11) | 0 | 0 | 2.33e-10 |
| Mul | UQ128.32 | 4.22 (4.16–5.09) | 4.22 (4.15–5.01) | 0 | 0 | 2.33e-10 |
| Mul | UQ128.96 | 4.33 (4.27–4.75) | 3.92 (3.84–4.14) | 512 | 0 | 0 |
| Div | Q64.32 | 4.60 (4.49–4.95) | 7.12 (6.98–7.62) | 0 | 0 | 2.33e-10 |
| Div | Q128.32 | 10.22 (9.97–10.71) | 25.82 (25.01–27.18) | 0 | 0 | 2.33e-10 |
| Div | Q128.96 | 34.26 (32.79–38.48) | 26.59 (25.83–34.39) | 0 | 0 | 1.26e-29 |
| Div | UQ64.32 | 2.39 (2.31–2.92) | 2.40 (2.31–3.07) | 0 | 0 | 2.33e-10 |
| Div | UQ128.32 | 8.13 (7.96–9.15) | 25.44 (24.57–31.07) | 0 | 0 | 2.33e-10 |
| Div | UQ128.96 | 30.77 (29.85–33.76) | 26.68 (25.77–29.09) | 0 | 0 | 1.26e-29 |
| MixedMul | Q64.32 | 3.77 (3.56–5.25) | 5.41 (5.17–8.04) | 0 | 256 | 2.33e-10 |
| MixedMul | Q128.32 | 6.85 (6.65–10.75) | 6.01 (5.65–8.65) | 0 | 0 | 2.33e-10 |
| MixedMul | Q128.96 | 5.25 (5.10–8.14) | 5.54 (5.34–7.92) | 256 | 256 | 0 |
| MixedMul | UQ64.32 | 2.34 (2.25–3.41) | 3.05 (2.89–4.04) | 0 | 256 | 2.33e-10 |
| MixedMul | UQ128.32 | 4.28 (4.18–6.50) | 4.38 (4.19–5.94) | 0 | 0 | 2.33e-10 |
| MixedMul | UQ128.96 | 4.39 (4.21–6.19) | 3.54 (3.42–4.99) | 256 | 256 | 0 |
