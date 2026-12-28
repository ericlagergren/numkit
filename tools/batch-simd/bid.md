# Exact BID columns to fixed-point cents

Measure `Bid32` to `Fixed32<2>` and `Bid64` to `Fixed64<2>` in typed
slices with a caller-owned destination. All methods check lengths first.
They report the index and error from the first failing conversion and
leave that row and all later rows untouched.

## Fast case

In the unsteered BID layout, a finite coefficient occupies the low 23 or
53 bits. The next 8 or 10 bits give the quantum exponent biased by 101 or
398. If that entire field is 99 or 396 respectively, the exponent is −2
and its top bits are 01. This excludes the steering prefix 11, infinities
and NaNs. Every such coefficient is canonical, fits in the destination
and already counts cents. A sign mask of 0 or −1 gives the signed value
as `(magnitude ^ mask) - mask`. Both signs of zero become fixed zero.

The [four paths](src/bin/bid/convert.rs) use distinct checks.

| CSV name | Operation |
| --- | --- |
| public | Apply `DecimalConvert::try_from_exact` to every row. |
| scalar | Check each exponent field and use the public conversion only on misses. |
| plain | Accumulate field mismatches with ordinary Rust operations on blocks of eight or four words. |
| explicit | Use `wide` masks for blocks of the same size. |

Both block paths send every row of a rejected block and the partial tail
through the public method. A failed field test alone says nothing about
whether conversion will succeed. For example, a coefficient with more
than 7 or 16 digits in a finite steered form encodes zero, and a quantum
of −3 can convert exactly if the coefficient ends in a zero.

The [integer reference](src/bin/bid/oracle.rs) decodes both layouts. It
classifies all nonfinite words, replaces redundant coefficients with
zero, scales by individual checked factors of ten in `i128`, and narrows
once. A multiplication that exceeds `i128` cannot later fit the smaller
fixed destination. Any nonzero division remainder precludes an exact
integer result.

The [tests](src/bin/bid/tests.rs) cover every finite quantum, both
coefficient layouts at their boundaries, all compact sign masks, length
errors, shifted buffers, adjacent failures, all four nonfinite tags and
16,384 raw random words per width. This gives 51,612 cases with 206,448
comparisons of the outcome and full destination. Each timed case also
checks the expected first error and the complete output before timing.

## Reproduce

Use the [batch setup](README.md#reproduce) with an available CPU. Run
only targets supported by the host. The two recorded runs used the same
shared EPYC 9V74 guest, CPU 4, numkit `c4a1a008`, default crate features,
rustc 1.100.1, LLVM 23.1.5 and release defaults. Native Arm and machines
without AVX2 remain unmeasured.

```sh
set -eu
p=$(cat ../../rust-lint.txt)
for cpu in x86-64 x86-64-v3; do
    export RUSTFLAGS="-C target-cpu=$cpu"
    cargo "+$p" test --locked --release --bin bid
    cargo "+$p" build --locked --release --bin bid
    taskset -c 4 "${CARGO_TARGET_DIR:-target}/release/bid" > "/tmp/bid-$cpu.csv"
done
python3 summarize.py --bid /tmp/bid-x86-64.csv /tmp/bid-x86-64-v3.csv
```

The [driver](src/bin/bid/main.rs) uses two xorshift seeds, 17 and 919,
for the raw words. The compact cases have exponent −2 and random signs.
Zeros alternate signs. The steered and redundant cases consist entirely of
canonical large coefficients and noncanonical zeros, respectively. Mixed
replaces every other quantum with −3, making its coefficient divisible
by ten. Rare sets every 127th quantum to −1 starting at row zero. The
three errors inject a signaling NaN at row 0, a fractional cent at row
509 and an out-of-range coefficient at row 1024.

The [shared sampler](src/sampling.rs) uses 20 paired trials per seed.
The number of calls per trial is 65,536 divided by the rows visited
through the first error, rounded up and capped at 16,384. Warmup uses
one eighth of that count rounded up. S marks offsets of one input word
and three output words from 32-byte boundaries. Raw samples for
[x86-64](bid-x86-64.csv) and [v3](bid-x86-64-v3.csv) include counts,
input fingerprints and elapsed nanoseconds.

## Results

Selected times are median ns per column, including failures. The last
three columns show the median paired public/explicit ratio, its median
absolute deviation and the median paired plain/explicit ratio.

| Target | Bits, case | Rows | Scalar | Public | Plain | Explicit | Public/explicit | MAD | Plain/explicit |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| x86-64 | 32 compact | 1024 | 721.242 | 13662.883 | 190.047 | 190.594 | 74.253 | 8.553 | 1.006 |
| x86-64 | 32 mixed | 1024 S | 9003.672 | 15284.859 | 15913.625 | 17427.477 | 0.882 | 0.017 | 0.911 |
| x86-64 | 64 compact | 1024 S | 725.703 | 12345.352 | 351.625 | 454.352 | 26.419 | 0.826 | 0.791 |
| x86-64 | 64 redundant | 1024 S | 13417.203 | 13058.148 | 14078.422 | 14132.961 | 0.916 | 0.059 | 0.995 |
| x86-64-v3 | 32 compact | 7 | 8.942 | 95.291 | 89.569 | 91.143 | 1.026 | 0.065 | 0.989 |
| x86-64-v3 | 32 compact | 1024 | 1106.438 | 14397.031 | 133.406 | 133.484 | 108.874 | 10.694 | 1.007 |
| x86-64-v3 | 32 rare | 1024 S | 809.664 | 12245.430 | 985.156 | 978.664 | 12.353 | 0.362 | 0.998 |
| x86-64-v3 | 32 snan | 1024 S | 9.238 | 9.087 | 11.413 | 11.401 | 0.798 | 0.012 | 1.003 |
| x86-64-v3 | 32 overflow | 1025 S | 701.992 | 12186.125 | 131.992 | 130.977 | 92.353 | 2.839 | 1.005 |
| x86-64-v3 | 64 compact | 65537 S | 70952.500 | 876026.500 | 21602.500 | 23691.000 | 40.815 | 2.437 | 0.919 |
| x86-64-v3 | 64 steered | 1024 S | 11669.484 | 11495.945 | 12221.875 | 12778.352 | 0.901 | 0.039 | 0.971 |
| x86-64-v3 | 64 mixed | 1024 S | 8650.781 | 13994.789 | 15072.898 | 15037.531 | 0.936 | 0.047 | 1.006 |
| x86-64-v3 | 64 inexact | 1024 S | 372.888 | 5593.171 | 149.953 | 153.953 | 36.038 | 0.944 | 0.977 |

The large public/explicit ratios include specialization for the common
exponent. On compact columns of 1,024 and 65,537 rows, plain/explicit
was 0.791–1.007. Disassembly showed packed comparisons and sign handling
in both block paths on both builds. These samples provide no reason to
add a vector dependency to numkit.

On dense mixed, steered and redundant workloads, public/explicit fell to
0.882–0.981. Testing every lane again through the general conversion
cost time. The scalar specialization took 0.591–0.610 of the public
time on mixed inputs by recognizing the remaining compact words.
These synthetic cases support testing a plain block path with specialized
row fallback on representative data before choosing a production API.
