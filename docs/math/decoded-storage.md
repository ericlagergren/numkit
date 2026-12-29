# Decoding BID columns for repeated scans

The [experiment](../../tools/noalloc/examples/decoded_storage.rs) compares
three packed BID words with private records named `DecimalFast32`,
`DecimalFast64` and `DecimalFast128`. Each record stores an unsigned
coefficient in a native integer of the original width, a signed `i16`
exponent, a one-byte class and a sign. Native alignment leaves padding
after the fields at the two larger widths on x86-64.

## What survives the conversion?

For a format with p significant digits, subtract p − 1 from the minimum
and maximum normal adjusted exponents to get the limits on the stored
exponent. Compile-time assertions check that both fit `i16`.

| BID width | Digits | Stored exponent | Packed bytes | Decoded bytes | Decoded alignment |
| --- | ---: | ---: | ---: | ---: | ---: |
| 32 | 7 | −101 to 90 | 4 | 8 | 4 |
| 64 | 16 | −398 to 369 | 8 | 16 | 8 |
| 128 | 34 | −6176 to 6111 | 16 | 32 | 16 |

Finite values keep their coefficient and quantum, including trailing
zeros and the sign and exponent of zero. NaNs use the coefficient field
for the diagnostic and keep their sign and signaling bit. The exponent
field is zero for every special value. No rounding occurs during packing
or unpacking. The experiment compares each repacked word to
`x.canonical().to_bits()`. An out-of-range finite coefficient becomes
zero at the original exponent, and an out-of-range NaN diagnostic becomes
zero. Keep the original word when redundant bits must survive.

The checks exercise every exponent at both zero and the largest coefficient,
explicit edge cases, and 65,536 deterministic bit patterns per width.
They also compare the result bits and flags of half-even BID addition before
and after a round trip. Quiet NaNs keep their diagnostics, signaling NaNs
raise invalid operation, and the test covers overflow and inexact addition.
All arithmetic runs on the BID implementation.

## Reproduce

```sh
cargo +1.94.0 build --release --locked --manifest-path tools/noalloc/Cargo.toml --example decoded_storage
exe=tools/noalloc/target/release/examples/decoded_storage
"$exe" --check
nm -S --size-sort --radix=d -C "$exe" | grep -E 'DecimalFast(32|64|128)::(unpack|pack)'
for i in 1 2 3 4 5
do
    taskset -c 3 "$exe" > "decoded-$i.csv"
done
```

Adjust the path for `CARGO_TARGET_DIR` and choose a CPU available to the
process. The [paired harness](../../tools/noalloc/examples/storage/mod.rs)
also runs the [512-bit storage experiment](wide-storage.md). Each process
alternates the order of 11 paired trials after warmup. Each side times
batches of eight passes for at least 4 ms.

Both arrays are contiguous and have the same input order. The source is
a deterministic stream of raw words, including specials and redundant
encodings. The `convert` row measures unpacking and repacking the first
128 records, including non-inlined calls. The other rows compare scans of
packed and already decoded values. Both sum the same sign, class and
quantum checksum, which excludes the coefficient. Packed scans use the
public BID accessors. The harness checks matching sums over the same
prefix before timing each side.

Small scans visit 128 records on each side. Large scans visit the same
number of records in 36 MiB of packed input and 72 MiB of decoded input.
The equal-footprint scans visit 36 MiB on each side and half as many
decoded records. These sizes describe array storage. No hardware cache
or traffic counters were collected.

## Code and stack

The following byte counts come from the release build on x86-64 Linux
with Rust 1.94.0. Symbol sizes exclude callees and shared tables.
Use `objdump -d -C "$exe"` to inspect the same symbols. The stack column
counts register saves and space reserved by the unpack function itself.
It excludes the return address, caller-provided storage and nested calls.
The three pack functions used no local stack space on this build.

| BID width | Unpack code | Pack code | Unpack stack |
| --- | ---: | ---: | ---: |
| 32 | 204 | 115 | 24 |
| 64 | 251 | 148 | 40 |
| 128 | 303 | 156 | 72 |

## Measured costs

The five runs used CPU 3 on a shared AMD EPYC 9V74 virtual machine with
five logical CPUs and 32 MiB of reported L3 cache. The one-minute load
average sampled around the runs ranged from 4.10 to 6.54. Each cell gives
the median of five process medians and their range. The conversion loop
passes each result to `black_box` and excludes array writes.

| Width | Unpack, ns/record | Pack, ns/record |
| --- | ---: | ---: |
| Bid32 | 8.974 (4.272–13.903) | 5.313 (2.511–6.251) |
| Bid64 | 19.570 (10.152–40.655) | 5.941 (2.907–14.692) |
| Bid128 | 18.679 (10.068–18.828) | 5.295 (3.689–5.923) |

For each scan, divide the decoded time per row by the packed time per
row within each trial before computing the paired ratio medians.

| Input and scan | Packed ns/row | Decoded ns/row | Paired ratio |
| --- | ---: | ---: | ---: |
| Bid32, small | 4.697 (2.278–8.667) | 1.051 (0.520–1.756) | 0.215 (0.200–0.231) |
| Bid32, large | 7.269 (2.920–8.196) | 1.379 (0.563–1.563) | 0.177 (0.163–0.195) |
| Bid32, equal bytes | 8.795 (4.323–11.247) | 1.484 (0.814–2.284) | 0.180 (0.148–0.224) |
| Bid64, small | 6.152 (2.890–9.310) | 1.801 (0.718–1.942) | 0.241 (0.234–0.247) |
| Bid64, large | 5.951 (3.777–10.962) | 1.913 (0.900–2.785) | 0.252 (0.232–0.314) |
| Bid64, equal bytes | 7.077 (3.956–11.875) | 1.777 (0.924–3.039) | 0.254 (0.183–0.274) |
| Bid128, small | 4.742 (2.303–7.736) | 1.300 (0.592–1.655) | 0.264 (0.223–0.272) |
| Bid128, large | 7.086 (5.095–8.510) | 4.463 (2.591–4.693) | 0.574 (0.421–0.669) |
| Bid128, equal bytes | 6.853 (5.092–8.761) | 3.279 (1.742–4.834) | 0.488 (0.385–0.489) |

Classification took less time per record on the predecoded arrays in
these runs. That benefit came with twice the storage, an initial decode
and a separate conversion for writing BID. Timings varied substantially
under load. The [reuse study](storage-reuse.md) includes materializing the decoded
column and writing canonical BID at the end. Neither experiment times
arithmetic or establishes a general dispatch threshold.
