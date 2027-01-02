# Adaptive evaluation at matched relative widths

The [host probe](../../tools/noalloc/examples/refinement_cost.rs)
measures point expressions with decimal and binary endpoints. Each
evaluation starts from the original expression and builds a fresh
refinement cache. The probe calls [`refine_with`](../../crates/numkit/src/real/adaptive.rs)
at each scheduled precision and checks the relative width from the
endpoints. The CSV distinguishes a certified width from a precision
ceiling. The historical runs used `Accuracy::relative` and read node
evaluations, cache hits, terms and reductions from `Evaluator::progress()`.
Those experimental APIs were removed. The current probe computes the
relative width directly and counts explicit refinement calls.

## Inputs and checks

Let δ = 2⁻⁸⁰. The following expressions represent the same positive
irrational number.

* `Subtract` evaluates √(1 + δ) − 1. The square root is so close to
  one that subtraction loses about 81 bits of relative accuracy.
* `Divide` evaluates δ / (√(1 + δ) + 1). Its denominator stays near two.

On the nonnegative axis f(y) = y(y + 2) increases strictly. For every
enclosure [l,h], even at a precision stop, the probe converts the
endpoints to exact rationals and checks 0 ≤ l < h and f(l) ≤ δ ≤ f(h).
It then independently checks h − l ≤ l × 2⁻ᵏ against the stop reason.
The achieved bits column reports the largest nonnegative integer b
for which h − l ≤ l × 2⁻ᵇ. A dash means even b = 0 failed.

`Exp` evaluates exp(1), exercising argument reduction and series
summation. With S the rational sum of 1/j! for j = 0 through 160,
the probe requires [l,h] to contain [S, S + 1/(160 × 160!)].
The omitted positive terms are bounded by the geometric tail after
1/160! with ratio 1/161. These are mathematical witnesses for the
selected inputs. The checks trust the library's exact rational
arithmetic and endpoint conversions.

For d decimal places of relative accuracy, choose k = ⌈d log₂10⌉.
Both endpoint types represent the same tolerance 2⁻ᵏ exactly.
The check uses the enclosures before any grid formatting.

| d | 16 | 34 | 70 | 100 | 1,000 | 4,096 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| k | 54 | 113 | 233 | 333 | 3,322 | 13,607 |

The CSV also includes k = 32, 256 and 512. Working precision starts at
16 bits or 5 decimal digits and doubles up to the cap. The two caps are
k + 112 and k + 32 bits. Decimal caps use ⌈0.30103 × cap⌉ digits.
The schedules round differently, so two runs can finish at different
achieved widths even for the same goal. The series check uses only the
larger cap and k ≤ 512 to keep the fixed rational witness much narrower
than the requested enclosure.

## Reproduce

```sh
rustc +1.94.0 -Vv
cargo +1.94.0 build --release --locked --manifest-path tools/noalloc/Cargo.toml \
    --features count --example refinement_cost
exe=tools/noalloc/target/release/examples/refinement_cost
for i in 1 2 3 4 5
do
    taskset -c 3 "$exe" > "trial-$i.csv" || exit 1
done
```

Adjust the executable path and logical CPU for the host. Each process
reports 86 configurations in six trials, reversing the order of the
cases on alternate trials within each radix and goal. Setup builds
the expression, accuracy request and precision schedule from the prepared tolerance.
The first call evaluates that expression once. It can share already
initialized process state with earlier cases. The setup and first-call
measurements repeat unchanged on all six output rows.

Each warm trial averages calls until at least 20 ms of evaluation time
have elapsed. Timings include allocator instrumentation, result creation
and clock overhead. Exact checks, comparison with the
first result, result destruction and CSV output take place outside the
evaluation timer. Every repeat must agree with the first report,
including bounds, work and stop reason.

The [single-threaded allocator](../../tools/noalloc/src/counter.rs)
counts allocation, zeroed allocation and reallocation calls. Peak bytes
measure the greatest increase in live requested heap storage over the
start of that phase. Existing input buffers are in the baseline.
Reallocation replaces the old size with the new size. Internal allocator
overhead, stack frames and resident memory are outside this count.
After dropping each warm result the probe checks that live requested bytes
return to the level before cloning the request.

## Measurements

These historical results used the original evaluator and include its
scratch and reduction counters. Run the probe again for timings and
allocations from the current implementation.

The run used Rust 1.94.0 (LLVM 21.1.8) on x86-64 Linux 6.18.64,
logical CPU 3 of an AMD EPYC 9V74 guest. The guest exposed five
logical CPUs and a shared quota of four CPUs. The one-minute load
average at launch ranged from 6.12 to 6.72. The timing variability
limits what these measurements say about other workloads or hosts.

All times below are **microseconds**. Each warm time is the median
of five process medians over the six trials. The value after ± is
the median absolute deviation across processes. Take ratios within a
trial before calculating medians. For setup and first calls, use the
five individual process values. The CSV times are in nanoseconds.
All 86 configurations had identical work counts, achieved bits,
allocation counts and peak bytes across processes. First and warm
evaluations agreed on allocation counts and peak bytes.

The two compiled `evaluate_with_reductions` entry points saved six
registers apiece and reserved 0x498 and 0x538 bytes respectively.
That gives 1,224 and 1,384 bytes for their own stack frames including
register saves. These build-specific counts exclude return addresses,
callers and callees. They cannot bound total stack usage.

```sh
objdump -Cd "$exe" | grep -A7 'evaluate_with_reductions>:$'
```

### Cancellation with the larger cap

For paired counts, the first value is subtraction and the second
division. P is the precision of the last pass, in decimal digits or
binary bits like the cap. B is the achieved relative accuracy in bits.
The calls column counts allocator requests and peak is in bytes. S/D is the
paired ratio of warm evaluation times. The scratch counts were seven
retained enclosures for subtraction and eight for division.

| Radix | d | Cap | P | B | Passes | Nodes | Calls | Peak | Subtract | Divide | S/D |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| decimal | 16 | 50 | 50 / 20 | 81 / 63 | 5 / 3 | 22 / 17 | 36 / 13 | 1456 / 1232 | 18.00 ± 4.24 | 19.57 ± 6.78 | 0.96 ± 0.06 |
| decimal | 34 | 68 | 68 / 40 | 140 / 130 | 5 / 4 | 22 / 22 | 40 / 55 | 1624 / 1632 | 14.45 ± 3.24 | 21.83 ± 5.92 | 0.66 ± 0.02 |
| decimal | 70 | 104 | 104 / 80 | 261 / 262 | 6 / 5 | 25 / 27 | 188 / 146 | 1960 / 1904 | 25.12 ± 7.41 | 35.53 ± 11.51 | 0.73 ± 0.04 |
| decimal | 100 | 134 | 134 / 134 | 360 / 442 | 6 / 6 | 25 / 31 | 186 / 268 | 2128 / 2160 | 29.89 ± 5.82 | 45.06 ± 6.28 | 0.55 ± 0.01 |
| decimal | 1000 | 1034 | 1034 / 1034 | 3350 / 3432 | 9 / 9 | 31 / 40 | 652 / 821 | 8888 / 9856 | 209.40 ± 85.55 | 515.16 ± 193.21 | 0.37 ± 0.01 |
| decimal | 4096 | 4130 | 4130 / 4130 | 13635 / 13716 | 11 / 11 | 35 / 46 | 1118 / 1351 | 31472 / 35048 | 1819.46 ± 535.01 | 3612.96 ± 94.82 | 0.47 ± 0.05 |
| binary | 16 | 166 | 166 / 64 | 83 / 62 | 5 / 3 | 17 / 15 | 219 / 99 | 1312 / 1240 | 21.75 ± 5.52 | 15.35 ± 2.56 | 1.53 ± 0.08 |
| binary | 34 | 225 | 225 / 128 | 142 / 126 | 5 / 4 | 17 / 19 | 228 / 215 | 1376 / 1432 | 23.09 ± 3.18 | 27.97 ± 8.07 | 0.92 ± 0.02 |
| binary | 70 | 345 | 345 / 256 | 262 / 254 | 6 / 5 | 19 / 22 | 340 / 339 | 1616 / 1680 | 39.79 ± 11.67 | 39.48 ± 11.66 | 0.98 ± 0.25 |
| binary | 100 | 445 | 445 / 445 | 362 / 443 | 6 / 6 | 19 / 25 | 308 / 460 | 1608 / 1880 | 65.65 ± 11.60 | 100.09 ± 51.55 | 0.64 ± 0.17 |
| binary | 1000 | 3434 | 3434 / 3434 | 3351 / 3432 | 9 / 9 | 25 / 34 | 611 / 886 | 5072 / 6840 | 371.32 ± 151.03 | 528.95 ± 237.07 | 0.70 ± 0.04 |
| binary | 4096 | 13719 | 13719 / 13719 | 13636 / 13717 | 11 / 11 | 29 / 40 | 4861 / 6266 | 33040 / 40016 | 7418.50 ± 1932.52 | 7487.90 ± 2236.48 | 0.82 ± 0.05 |

Both forms met every goal. At d = 16 the division avoided two
passes in both radices. At d = 4,096 both forms used eleven passes
and subtraction needed fewer nodes and less peak heap storage.
Avoiding cancellation alone does not predict total cost.

### Cancellation with the tighter cap

All 18 subtraction cases stopped at `Precision`. The times include
work through the failed attempt. Division met all 18 goals, including
the six reference widths below. For example, at d = 4,096 the goal
requires 13,607 bits. The binary subtraction achieved 13,556 bits and
the division achieved 13,637 bits.

| Radix | d | Cap | P | B | Passes | Nodes | Calls | Peak | Subtract | Divide |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| decimal | 16 | 26 | 26 / 20 | 0 / 63 | 4 / 3 | 18 / 17 | 14 / 13 | 1232 / 1232 | 14.64 ± 4.96 | 15.60 ± 1.22 |
| decimal | 34 | 44 | 44 / 40 | 60 / 130 | 5 / 4 | 22 / 22 | 36 / 55 | 1456 / 1632 | 14.02 ± 3.02 | 21.20 ± 5.28 |
| decimal | 70 | 80 | 80 / 80 | 180 / 262 | 5 / 5 | 22 / 27 | 90 / 146 | 1840 / 1904 | 19.74 ± 7.34 | 41.31 ± 17.78 |
| decimal | 100 | 110 | 110 / 110 | 281 / 362 | 6 / 6 | 25 / 31 | 188 / 270 | 1968 / 2000 | 25.78 ± 6.48 | 46.85 ± 11.73 |
| decimal | 1000 | 1010 | 1010 / 1010 | 3270 / 3352 | 9 / 9 | 31 / 40 | 652 / 821 | 8680 / 9720 | 180.63 ± 30.99 | 496.75 ± 125.59 |
| decimal | 4096 | 4106 | 4106 / 4106 | 13555 / 13636 | 11 / 11 | 35 / 46 | 1114 / 1347 | 31264 / 34912 | 1271.06 ± 113.68 | 4664.29 ± 1018.90 |
| binary | 16 | 86 | 86 / 64 | 3 / 62 | 4 / 3 | 15 / 15 | 175 / 99 | 1232 / 1240 | 33.88 ± 15.83 | 15.01 ± 4.89 |
| binary | 34 | 145 | 145 / 128 | 62 / 126 | 5 / 4 | 17 / 19 | 239 / 215 | 1344 / 1432 | 26.43 ± 11.05 | 25.32 ± 8.66 |
| binary | 70 | 265 | 265 / 256 | 182 / 254 | 6 / 5 | 19 / 22 | 336 / 339 | 1536 / 1680 | 33.07 ± 7.03 | 36.84 ± 2.96 |
| binary | 100 | 365 | 365 / 365 | 282 / 363 | 6 / 6 | 19 / 25 | 306 / 462 | 1544 / 1856 | 54.82 ± 16.25 | 105.83 ± 15.26 |
| binary | 1000 | 3354 | 3354 / 3354 | 3271 / 3352 | 9 / 9 | 25 / 34 | 661 / 952 | 5824 / 7568 | 318.66 ± 92.26 | 441.92 ± 33.53 |
| binary | 4096 | 13639 | 13639 / 13639 | 13556 / 13637 | 11 / 11 | 29 / 40 | 4943 / 6396 | 32960 / 40264 | 6808.94 ± 2615.23 | 10724.27 ± 3626.36 |

### Series work for exp(1)

All series cases succeeded. The evaluator retained up to three
enclosures. There were no subdivisions or logarithm reduction roots
in any of the workloads. Ordinary square root nodes in the cancellation
expressions count as nodes.

| Radix | d | Cap | P | B | Passes | Nodes | Terms | Halvings | Calls | Peak | Warm |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| decimal | 16 | 50 | 20 | 58 | 3 | 4 | 39 | 3 | 5 | 1200 | 77.19 ± 3.16 |
| decimal | 34 | 68 | 40 | 124 | 4 | 5 | 70 | 4 | 760 | 1560 | 199.97 ± 48.25 |
| decimal | 70 | 104 | 80 | 256 | 5 | 6 | 122 | 5 | 2146 | 1792 | 447.11 ± 133.70 |
| decimal | 100 | 134 | 134 | 435 | 6 | 7 | 199 | 6 | 4281 | 2152 | 1102.64 ± 345.26 |
| binary | 16 | 166 | 64 | 58 | 3 | 4 | 38 | 3 | 219 | 1136 | 75.32 ± 21.89 |
| binary | 34 | 225 | 128 | 121 | 4 | 5 | 68 | 4 | 1390 | 1272 | 164.79 ± 22.08 |
| binary | 70 | 345 | 256 | 249 | 5 | 6 | 118 | 5 | 3473 | 1536 | 422.25 ± 152.61 |
| binary | 100 | 445 | 445 | 437 | 6 | 7 | 195 | 6 | 6797 | 1904 | 1260.02 ± 583.34 |

### Setup and first evaluation

These two ends of the grid use the larger cap. The first-call
numbers are particularly sensitive to scheduling because each
process contributes only one observation per case.

| Radix | d | Form | Setup calls | Setup peak | Setup time | First calls | First peak | First time |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| decimal | 16 | Subtract | 6 | 1152 | 1.58 ± 0.25 | 36 | 1456 | 50.49 ± 0.88 |
| decimal | 16 | Divide | 7 | 1344 | 0.87 ± 0.07 | 13 | 1232 | 21.40 ± 2.50 |
| decimal | 4096 | Subtract | 7 | 5160 | 1.53 ± 0.17 | 1118 | 31472 | 786.90 ± 48.49 |
| decimal | 4096 | Divide | 8 | 5352 | 0.46 ± 0.10 | 1351 | 35048 | 5920.95 ± 405.37 |
| binary | 16 | Subtract | 6 | 1152 | 1.17 ± 0.16 | 219 | 1312 | 49.31 ± 2.95 |
| binary | 16 | Divide | 7 | 1344 | 0.66 ± 0.05 | 99 | 1240 | 21.60 ± 1.80 |
| binary | 4096 | Subtract | 6 | 1152 | 1.33 ± 0.09 | 4861 | 33040 | 3666.37 ± 120.46 |
| binary | 4096 | Divide | 7 | 1344 | 1.01 ± 0.13 | 6266 | 40016 | 12235.41 ± 8578.46 |

## Point rewrite and local refinement

The subtraction now uses the original displacement δ to enclose
δ / (√(1 + δ) + 1) once the square root's domain has been certified.
It intersects that enclosure with ordinary subtraction. All 18 tight
cases pass at the original starting precisions, targets and ceilings.
The [regression test](../../crates/numkit/tests/real/root_difference.rs)
checks the polynomial containment and relative width exactly. In this
table, P is the final significant working precision and B is the achieved
relative accuracy in bits.

| Target bits | Decimal cap | Decimal P | Decimal B | Binary cap | Binary P | Binary B |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 20 | 20 | 63 | 64 | 64 | 62 |
| 54 | 26 | 20 | 63 | 86 | 64 | 62 |
| 113 | 44 | 40 | 130 | 145 | 128 | 126 |
| 233 | 80 | 80 | 262 | 265 | 256 | 254 |
| 256 | 87 | 80 | 262 | 288 | 288 | 286 |
| 333 | 110 | 110 | 362 | 365 | 365 | 363 |
| 512 | 164 | 160 | 528 | 544 | 544 | 542 |
| 3322 | 1010 | 1010 | 3352 | 3354 | 3354 | 3352 |
| 13607 | 4106 | 4106 | 13636 | 13639 | 13639 | 13637 |

The same probe's `--shared` argument compares `step()` with doubling
through explicit calls to `refine_with`. The binary workload is
((2¹³² + 1/3) − 2¹³² + exp(1)) + exp(1), with one shared `exp(1)`
node. Both policies start at 16 bits and must certify an absolute width
of 2⁻⁸. The probe verifies containment against 1/3 plus twice the
independent exponential witness above. It checks the width using exact
endpoint rationals.

Uniform doubling used 16, 32, 64, 128 and 256 bits on each uncertain
node. The already exact leaves needed only the initial pass. This
historical adaptive trace gives the precision of each node evaluation.
A dash means the cached enclosure was reused.

| Pass | 1/3 | Large sum | Difference | exp(1) | First addition | Final addition |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 16 | 16 | 16 | 16 | 16 | 16 |
| 2 | — | 32 | 21 | — | 20 | 19 |
| 3 | — | 64 | 37 | — | 36 | 35 |
| 4 | — | 128 | 69 | — | 68 | 67 |
| 5 | — | 148 | 69 | 20 | 68 | 67 |

Only two adaptive evaluations used 128 bits or more, compared with
twelve under uniform doubling. The
[trace test](../../crates/numkit/src/real/adaptive/local.rs)
checks the same result and counters when each pass is driven by
one-unit slices.

The shared probe built revision `8736e5f5` with Rust 1.94.0 at release
optimization level 1 on x86-64 Linux 6.18.64, logical CPU 4 of an AMD
EPYC 9V74 guest. Each of
five processes ran six warm trials with both policies. The table gives
the median of the process medians and their median absolute deviation.
Work and peak heap storage matched across all trials. To reproduce,
set `CARGO_PROFILE_RELEASE_OPT_LEVEL=1` for the release build command
above, then pass `--shared` to the executable.

| Policy | Passes | Nodes | Cache hits | Series terms | Reductions | Peak bytes | Warm μs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Uniform doubling | 5 | 32 | 14 | 118 | 5 | 2984 | 984.97 ± 242.28 |
| Local refinement | 5 | 25 | 13 | 17 | 2 | 2568 | 142.81 ± 58.95 |

## Cooperative passes

The [resumption probe](../../tools/noalloc/examples/resumption_cost.rs)
compares one uninterrupted pass with one-unit slices at 16 working digits
or bits. It counts slices until `step_with_budget(1)` reports completion.
The historical probe derived the allowed slice count from the
uninterrupted pass's counters. The four historical inputs are √2 − 1, a shared
argument in sin(100) + cos(100), erfc(−7) with a nested π series, and
3 raised to −2¹⁰⁰ with 100 directed power steps.

```sh
cargo +1.94.0 build --release --locked --manifest-path tools/noalloc/Cargo.toml \
    --features count --example resumption_cost
taskset -c 4 tools/noalloc/target/release/examples/resumption_cost
```

The comparison uses the starting evaluator at `92ee946d` and the
checkpoint implementation before the separate wide-power and local
precision changes. Both builds use Rust 1.94.0 on the same x86-64
AMD EPYC 9V74 Linux guest. For each uninterrupted time, the probe
creates a fresh evaluator for each pass and takes the median of seven
100 ms samples. The table reports the medians from three processes per
build, run in alternating order. Timing includes allocator instrumentation
and result destruction.

Paused heap bytes are the maximum live requested bytes retained at the end
of a paused call, after subtracting the live bytes before the evaluator was
created. Input expression storage is already in the baseline. Completed
heap bytes are measured after the last slice in the checkpoint build. The
probe also drops an evaluator halfway through a pass and checks that it
releases all of its retained heap bytes.

| Radix | Input | Before µs | After µs | Change | Before paused bytes | After paused bytes | After completed bytes | Units to finish |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| decimal | arithmetic | 3.03 | 3.13 | +3.1% | 1824 | 6840 | 2080 | 4 |
| decimal | paired | 71.56 | 68.18 | -4.7% | 1456 | 6472 | 1456 | 34 |
| decimal | nested | 730.33 | 760.68 | +4.2% | 1456 | 6472 | 1456 | 177 |
| decimal | power | 25.40 | 26.56 | +4.6% | 1568 | 6600 | 1712 | 103 |
| binary | arithmetic | 3.07 | 3.15 | +2.4% | 1640 | 6016 | 1896 | 4 |
| binary | paired | 43.27 | 31.91 | -26.2% | 1272 | 5648 | 1272 | 17 |
| binary | nested | 668.63 | 453.51 | -32.2% | 1272 | 5648 | 1272 | 145 |
| binary | power | 28.61 | 24.55 | -14.2% | 1384 | 5776 | 1528 | 103 |

Before resumption, the three metered kernels spent each one-unit slice
readmitting the active node. They reached zero series terms and zero
reductions. With the continuation, all eight cases completed and matched
the uninterrupted bounds. The additional retained heap while paused was
5,016 bytes for decimal and 4,376 bytes for binary in these fixtures.
After completing or dropping a pass, the evaluator released its suspended
arithmetic state. The inline evaluator occupied 240 decimal or 224 binary
bytes, compared with 368 or 328 bytes at the starting revision.

The median unrestricted times increased by up to 4.6% on this fixture set.
The binary kernel times were lower in this run. Timing depends on the
workload, binary layout and host scheduling.
