# Certified decimal exp measurements

Baseline and patch base `3d7992c9cd8dca8612a63bd6b120ddc30dd0446a`.
Native Linux x86-64, AMD EPYC 9V74, Rust 1.101.0, default release code
generation and the baseline crate's `alloc` feature. Current builds
enable the decimal kernels with `apd`.
No native ARM64 run was available. The Linux AArch64 cross-check tests
compilation only.

## How to repeat

From the repository root with Python 3 and GNU/Linux libmpfr.so.6,
run [the benchmark driver](../../tools/bench_certified_exp.py) on each
native host. It builds the opt-in [unit-test harness](../../crates/numkit/src/math/certified_exp/bench.rs).
The counting allocator and timing code are excluded from normal builds.
The driver passes `--features alloc` for the historical benchmarks. For
revisions with separate decimal support, change that argument to
`--features apd` in the driver's `build()` before running these commands.

```sh
git rev-parse HEAD
rustc -Vv
uname -m
python3 -B tools/bench_certified_exp.py --methods control adaptive > recurrence.csv
python3 -B tools/bench_certified_exp.py --methods burst --repeat 3 > burst.csv
python3 -B tools/bench_certified_exp.py --methods burst --inputs 17.3125 -17.3125 > squares.csv
dense=$(python3 -c 'print("0." + "123456789" * 240)')
python3 -B tools/bench_certified_exp.py --precisions 128 256 512 768 1011 1012 1013 1536 2048 \
    --inputs 0.7 -0.7 17.3125 -17.3125 "$dense" "-$dense" --methods control burst --repeat 7 > grid.csv
for x in 1e-700 -1e-700 1e-1000 -1e-1000; do
    python3 -B tools/bench_certified_exp.py --precisions 1012 2048 10000 \
        --inputs="$x" --methods control burst --repeat 5 > "tiny-$x.csv"
done
```

## What the measurements include

[Raw measurements](certified-exp-bench.csv) report elapsed nanoseconds per
complete half-even call. Each process runs one test with one timing sample.
Input parsing, output formatting, process startup and independent validation
are outside the timer. Reduction covers the argument conversion. Series
includes extracting decimal windows, summing and combining them.
Reconstruction includes reciprocal and squares. The remainder includes
special-case checks, both destination projections, status comparisons, retry
logic and clock overhead. All stages accumulate over every attempt.
`last_w` is the final requested grid width before any adaptive guard.
Subtract one from `attempts` to obtain retries. Peak bytes are the maximum
additional live heap bytes requested through the global allocator above the
pre-call baseline, counting successful resizes at their new size. They
exclude the stack, allocator metadata and any internal resize copies.

A verified row means that both directed MPFR evaluations, converted
outwards to decimal and independently rounded by libmpdec, agreed with
the entire result including exponent. The harness also requires p digits
and exactly Inexact and Rounded for these normal cases. The separate
[regression cases](certified-exp.md#independent-checks) check all modes,
range flags and unrounded containment.

## Crossover

The sweep compares seven samples per method per input, alternating method
order. Each entry below is the range across the six signed inputs of the
ratio of median recurrence time to median bit-burst time. A ratio below
one favors the recurrence. These are observations on a shared host.
They are not confidence intervals or a portable crossover estimate.

| Requested digits | Minimum | Maximum |
| ---: | ---: | ---: |
| 128 | 0.57 | 1.22 |
| 256 | 0.76 | 1.54 |
| 512 | 0.83 | 2.82 |
| 768 | 0.90 | 10.30 |
| 1,011 | 2.08 | 23.63 |
| 1,012 | 8.99 | 26.59 |
| 1,013 | 9.56 | 27.74 |
| 1,536 | 13.79 | 48.57 |
| 2,048 | 13.93 | 90.04 |

Choose 1,024 **working places**. For inputs below one in
magnitude this starts at 1,012 requested digits. For ±17.3125 it starts
at 1,011. At 768 requested digits the dense positive input still favored
the recurrence. The repeat with four sparse inputs at 1,012, 2,048
and 10,000 digits favored bit burst in all 12 median comparisons. A
change of one digit can force another full evaluation of the recurrence,
which explains part of the variation. The threshold keeps ordinary low
precision on the original path. Recheck on other architectures.

## Large inputs

Elapsed seconds, including retries. Each control and adaptive entry is one
complete run. Bit burst uses the median of three complete runs. The ratio
divides control time by that median.

| Digits | x | Control | Adaptive | Bit burst | Ratio |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 10,000 | 0.7 | 0.7671 | 0.1494 | 0.002359 | 325× |
| 10,000 | -0.7 | 0.6623 | 0.2737 | 0.003256 | 203× |
| 100,000 | 0.7 | 59.7417 | 12.0149 | 0.093036 | 642× |
| 100,000 | -0.7 | 56.5906 | 10.8818 | 0.124213 | 456× |
| 1,000,000 | 0.7 | 3,125.2760 | 738.2850 | 1.150604 | 2,716× |
| 1,000,000 | -0.7 | 3,153.2232 | 765.6075 | 1.777730 | 1,774× |

At 1M digits for either sign the control used two attempts and peaked at
18,921,432 bytes. Adaptive reconstruction used one attempt and 9,462,464
bytes. Bit burst used one attempt and 6,716,280 bytes. In the positive
control, summation took 2,834.68 seconds and reconstruction took 290.59
seconds. Removing the repeated squares alone would leave the dominant
cost in place.

The million-digit control and adaptive calls used the first instrumented
build. Later revisions changed the candidate allocation check and the
no-enclosure error path, added tests and adjusted formatting. Neither
recurrence entered the error path. All other reported large rows and the
crossover grid were measured after those allocation changes.

The adaptive experiment changes only the working width and square
cuts of the original recurrence. It avoids a retry on these inputs.
Bit burst also removes the square-root term from the number of squares.
For 0.7 it uses one rational chunk and no squares. The additional
±17.3125 rows exercise multiple chunks and eight squares per endpoint
at each size.

The host was shared. Some evaluation processes, proof checks and builds
overlapped. The large rows are a scale check with limited replication.
Use the commands above on an otherwise idle host for performance decisions
that depend on small differences.
