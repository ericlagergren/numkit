# Checked fixed-point batches

The companion [BID conversion comparison](bid.md) uses the same trial
schedule for exact conversion to fixed-point cents.

This experiment compares same-scale addition and subtraction on
`Fixed32<2>` and `Fixed64<2>`. All four methods receive the same typed input
and output slices. Each must return the first overflow, write the successful
prefix and preserve everything else. Length errors must preserve the entire
destination.

| Method | Work per call |
| --- | --- |
| scalar | Check each row using `checked_add` or `checked_sub`. |
| public | Call numkit's [batch methods](../../crates/numkit/src/batch.rs), which try 64 rows, then 8, and pad a final block. |
| plain | Allow LLVM to vectorize a [sign-bit check](src/rows.rs) on eight 32-bit or four 64-bit words. |
| explicit | Use the same loop and slice conversions with `wide` 1.8.0 signed 256-bit vectors and their overflow masks. |

The two candidates commit a full block only if all lanes fit. For addition
the sign of an overflowing sum differs from both operands. For subtraction
the signs of the operands differ and the result sign differs from the
minuend. These are the sign bits of `(x ^ z) & (y ^ z)` and
`(x ^ z) & (x ^ y)`, respectively, with wrapping result `z`. Both candidates
replay a suspect block in order and check a partial tail row by row.
Comparing them controls for block size and fallback policy. Comparing each
to public also includes these choices.

The [tests](src/tests.rs) cover lengths 0 through 129, every word-aligned
offset modulo 32 bytes, three length mismatches, both overflow signs at
every position, adjacent failing rows and pairs of extreme values. The
[oracle](src/main.rs) adds or subtracts widened `i128` inputs, then tries
to narrow once. Each build checks 81,448 cases across both widths and
operations, with 325,792 comparisons of the result and destination.

## Reproduce

Run from this directory on Linux. Choose an available core and only use
targets supported by the host. The v3 build requires AVX2 and the other
x86-64-v3 features. For other targets, adjust `target-cpu` accordingly.

```sh
set -eu
pin=4
p=$(cat ../../rust-lint.txt)
rustc "+$p" -Vv
lscpu
for cpu in x86-64 x86-64-v3; do
    export RUSTFLAGS="-C target-cpu=$cpu"
    cargo "+$p" test --locked --release
    cargo "+$p" build --locked --release
    taskset -c "$pin" "${CARGO_TARGET_DIR:-target}/release/batch-simd" > "/tmp/$cpu.csv"
done
python3 summarize.py /tmp/x86-64.csv /tmp/x86-64-v3.csv
```

The driver uses xorshift64 with seeds 17 and 919, shifting out one extra
bit to make ordinary rows fit. Failing batches inject an overflow at the
zero-based `fail` index and an opposite overflow in the following row when
present. The inputs and destination start on 32-byte boundaries for
`shift=0`. For `shift=1` they start one, two and three words past those
boundaries. Each case checks all four methods against the oracle before
timing. The largest case touches 48 or 96 MiB per call across the three
slices, plus the final row.

Each method warms up for one eighth of the recorded call count, rounded
up. Timed calls include the length check, computation, writes, any replay,
and observation of the result and destination through `black_box`. No
storage allocation, validation or clock reading occurs inside the repeated
call loop. Each group has 20 trials. The starting method rotates and the
order reverses every four trials, so each method occupies each position
five times.

The CSV records an input fingerprint, calls per trial and four lists of
elapsed nanoseconds in trial order. [summarize.py](summarize.py) checks
the two input corpora and call counts match, pools both seeds and reports
median ns per call across 40 samples. Ratios are medians of paired times.
For `A/B`, a value above one favors B. Each `_mad` column gives the median
absolute deviation of those ratios. Failure timings count calls so an
early return gets no credit for skipped rows.

## Measurement conditions

The [x86-64](x86-64.csv) and [x86-64-v3](x86-64-v3.csv) samples used the
same numkit revision `c4a1a008` with default features, rustc 1.100.1
(`20ddd0171`, LLVM 23.1.5), release defaults and the target flags above.
Both ran on logical CPU 4 of a shared five-vCPU Linux KVM guest reporting
an AMD EPYC 9V74 and 32 MiB L3. Scheduling, clock frequency and memory
contention were uncontrolled. The guest supported AVX2 throughout. The
baseline build exercises the compile-time fallback with SSE2 enabled and
AVX2 disabled. A physical host without AVX2 and native Arm remain untested.

Inspect `objdump -Cd` output for `batch_add`, `batch_sub` and each
candidate's `methods::plain` and `methods::explicit` symbols. On x86-64
the public and explicit methods used packed SSE2 adds and subtracts in
both widths. The short plain loops used scalar arithmetic. On v3, both
the public and explicit methods used 256-bit AVX2 arithmetic. The short
plain loops used it only for 32-bit words.

## Selected medians

Times are ns per call. S marks shifted slices. The last two columns show
the paired public/explicit ratio and its median absolute deviation.

| Target | Bits, op | Rows | Fail | Scalar | Public | Plain | Explicit | Ratio | MAD |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| x86-64 | 32 add | 7 | — | 11.469 | 27.525 | 13.734 | 12.097 | 2.253 | 0.066 |
| x86-64 | 32 add | 64 | — | 109.965 | 15.107 | 50.166 | 14.393 | 1.056 | 0.018 |
| x86-64 | 32 add | 65 S | — | 107.316 | 31.118 | 53.400 | 15.481 | 1.992 | 0.149 |
| x86-64 | 32 sub | 1024 | — | 1555.294 | 169.393 | 666.668 | 174.067 | 0.973 | 0.011 |
| x86-64 | 64 sub | 1024 S | 0 | 8.422 | 25.137 | 10.549 | 9.026 | 2.681 | 0.120 |
| x86-64-v3 | 32 add | 1024 S | 509 | 885.671 | 136.945 | 109.687 | 73.161 | 1.927 | 0.093 |
| x86-64-v3 | 32 sub | 1024 | — | 1581.265 | 76.091 | 119.473 | 72.942 | 1.040 | 0.015 |
| x86-64-v3 | 32 sub | 1024 S | — | 1553.777 | 101.134 | 153.987 | 88.307 | 1.058 | 0.104 |
| x86-64-v3 | 64 add | 1024 | — | 853.995 | 155.308 | 646.591 | 153.831 | 0.993 | 0.049 |
| x86-64-v3 | 64 add | 4194305 S | — | 8697304.500 | 4874859.000 | 6626894.500 | 5308188.500 | 0.866 | 0.088 |
| x86-64-v3 | 64 sub | 1025 S | 1024 | 830.399 | 213.540 | 669.629 | 181.246 | 1.160 | 0.048 |

Keep the current public kernels. At 1,024 and 65,537 successful rows,
the paired public/explicit ratios ranged from 0.945 to 1.178 across the
two builds. They fell to 0.866–0.996 in the largest case. At 1,024 aligned
rows on v3, explicit 64-bit addition outpaced the short plain loop by
4.204×, yet the public method had already vectorized the larger blocks
and its paired ratio to explicit was 0.993.

Short slices and early failures favor less setup. For seven 32-bit rows,
the explicit candidate only runs the scalar tail. Its advantage over
the public path therefore cannot be attributed to vector arithmetic.
The failed block at row 509 also takes less scalar replay in a short
block. A separate trial could keep the current blocks and simplify
the partial tail. These measurements alone do not justify adding a
dependency or changing the const path.
