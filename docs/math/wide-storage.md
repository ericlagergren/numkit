# What would a 512-bit decimal column cost?

The [experiment](../../tools/noalloc/examples/wide_storage.rs) compares
`Fixed256<2>` and `Scaled256` with private, signed 512-bit records.
It models a column whose coefficients usually fit in 256 bits, but where
the application might reserve room for larger values. All measurements
use values that fit at both widths.

The [decoded BID experiment](decoded-storage.md) uses the same timing
harness to compare packed and unpacked decimal interchange records.
The [follow-up study](storage-reuse.md) checks narrowing with independent
signed integer conversions and makes recommendations for both layouts.

## Range and quantum

At scale S a coefficient c represents c × 10^−S. An eight-word signed
coefficient ranges from −2^511 through 2^511 − 1. That covers all
153-digit coefficients and part of the 154-digit range. The four-word
range covers all 76-digit coefficients and part of the 77-digit range.

Widening repeats the sign bit in the high four words. Narrowing succeeds
only if widening the low half recovers all eight words. The checks include
both endpoints of each width, the first two values outside the narrower
range, and a set bit in an otherwise unused high word.

`Fixed512<S>` carries its `i16` scale in the type. `Scaled512` follows
[`Scaled256`](../../crates/numkit/src/fixed/scaled256.rs) and stores the
coefficient as arrays of bytes beside an `i32` scale, avoiding four bytes
of padding. Conversion preserves the scale, including zero at both scale
extremes. Neither format has signed zero. Neither conversion rounds or
sets arithmetic flags. Overflow on narrowing returns `None`.

## Reproduce

```sh
cargo +1.94.0 build --release --locked --manifest-path tools/noalloc/Cargo.toml --example wide_storage
exe=tools/noalloc/target/release/examples/wide_storage
"$exe" --check
nm -S --size-sort --radix=d -C "$exe" | grep -E 'wide_storage::(widen|narrow)'
for i in 1 2 3 4 5
do
    taskset -c 3 "$exe" > "wide-$i.csv"
done
```

Choose an available CPU and adjust the path for `CARGO_TARGET_DIR`.
`--check` runs the range and quantum assertions and prints the layouts.
The full run also checks scan checksums before timing. Each pair warms
both paths, alternates their order over 11 trials and samples batches
of eight passes for at least 4 ms per side. Data generation, allocation
and output are outside the timed loops.

The `convert` row reports 256 → 512 on the left and successful checked
512 → 256 on the right, cycling through 128 records. All other rows
compare scans of 256 bits on the left with 512 bits on the right. Both
scans sum a checksum of the low word and sign, also mixing in the stored
scale for runtime records. The fixed scale is 2. Runtime scales cycle
from −4 to 4. The scan reads selected fields, so the array footprint is
not a measure of actual memory traffic.

## Layout and generated code

Rust 1.94.0 on x86-64 Linux produced the following sizes in bytes.
The code columns count the four non-inlined conversions used in the
timing runs. The added oracle can also emit copies of the fixed-scale
functions at the scale limits.

| Scale | 256-bit size / alignment | 512-bit size / alignment | Widen code | Narrow code |
| --- | ---: | ---: | ---: | ---: |
| Fixed | 32 / 8 | 64 / 8 | 42 | 68 |
| Runtime | 36 / 4 | 68 / 4 | 48 | 73 |

Inspect the same symbols with `objdump -d -C "$exe"`. On this build the
four functions neither adjusted the stack pointer nor accessed the stack
for local storage. The caller still supplies space for inputs and results.
Checking just the high four words matters here. Comparing a reconstructed
eight-word value to the whole input in an earlier build emitted a call
to `bcmp` and reserved stack space for a copy.

## Scan sizes and timing

The shared AMD EPYC 9V74 VM reported 32 KiB of L1 data cache and 32 MiB
of L3 for CPU 3. There were five logical CPUs. At 128 records each array
fits in L1. At 1,179,648 records the fixed columns occupy 36 and 72 MiB,
and the runtime columns occupy 40.5 and 76.5 MiB. For the equal-footprint
case the fixed columns both occupy 36 MiB and the runtime columns both
occupy 38.25 MiB. The wider arrays then hold 589,824 records each,
compared with 1,179,648 fixed or 1,114,112 runtime records at 256 bits.

The one-minute load average sampled around the runs ranged from 7.32 to
8.23. Each cell gives the median of five process medians and their range.
Conversion time includes the non-inlined call and passing the result to
`black_box`, with no destination array write.

| Scale | Widen, ns/record | Narrow, ns/record |
| --- | ---: | ---: |
| Fixed | 9.011 (8.501–16.713) | 7.395 (7.140–13.844) |
| Runtime | 10.003 (8.947–18.973) | 8.325 (7.264–16.056) |

For the final column divide the 512-bit time per row by its paired
256-bit time per row before computing the medians.

| Scale and scan | 256-bit ns/row | 512-bit ns/row | Paired ratio |
| --- | ---: | ---: | ---: |
| Fixed, small | 0.542 (0.418–1.316) | 0.540 (0.443–1.313) | 1.00 (0.96–1.06) |
| Fixed, large | 1.798 (1.678–4.227) | 5.837 (5.084–13.105) | 2.81 (2.55–3.26) |
| Fixed, equal bytes | 3.119 (1.616–6.990) | 6.261 (2.886–15.941) | 2.26 (1.92–2.49) |
| Runtime, small | 0.831 (0.585–1.564) | 0.808 (0.604–1.507) | 0.96 (0.80–1.02) |
| Runtime, large | 2.959 (2.184–5.147) | 6.285 (3.530–11.963) | 2.26 (1.89–2.90) |
| Runtime, equal bytes | 2.528 (1.709–6.463) | 4.450 (3.154–11.790) | 1.77 (1.51–2.04) |

Small scan ratios straddled one. The wider layouts took longer per
record in both larger scans. Absolute times varied substantially under
load. These results cover one CPU and one field selection. They do not
measure arithmetic, cache misses, other architectures or a threshold
for choosing a format. A public type would also need arithmetic,
rounding and condition reporting.
