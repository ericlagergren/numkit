# Bounded scratch for repeated BID scans

The [full-column experiment](storage-reuse.md) used a 72 MiB temporary
column for 36 MiB of packed BID. Can the same classification passes
and canonical output use 16 KiB of temporary space instead?

## Workload

The [example](../../tools/noalloc/examples/decoded_storage.rs) starts
from the same seeded raw words for each path. Every pass sums a key
from the sign, class and finite quantum exponent. The three paths
write one canonical BID word per input.

* **Packed** reads public accessors on each pass and writes canonical
  output directly from the input.
* **Full** unpacks once, scans the entire decoded column on each pass
  and repacks once.
* **Block** unpacks a block, scans it the requested number of times,
  repacks and reuses the buffer for the next block.

Full and Block call the same function with different slice lengths.
The wrapping sums commute across blocks. Operations that need a
complete pass before starting the next one may require a different
algorithm. This workload includes classification and conversions only.

The [driver](../../tools/noalloc/examples/storage/reuse.rs) checks
checksum agreement during warmup and every output word after timing.
`--check` also exercises two complete blocks and a 13-row tail at
each width. The [independent oracle](../../tools/noalloc/storage_oracle.py)
checks the formats and conversions separately.

## Working storage

For these layouts the decoded row is twice as wide as the packed
word. All three paths use a 36 MiB input and a 36 MiB output. The
table shows additional workspace per algorithm. The comparison
driver keeps both scratch columns and all three results live so it
can alternate paths and compare outputs.

| Format | Input rows | Decoded bytes/row | Block rows | Packed scratch | Full scratch | Block scratch |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| BID32 | 9,437,184 | 8 | 2,048 | 0 | 72 MiB | 16 KiB |
| BID64 | 4,718,592 | 16 | 1,024 | 0 | 72 MiB | 16 KiB |
| BID128 | 2,359,296 | 32 | 512 | 0 | 72 MiB | 16 KiB |

The [allocator counter](../../tools/noalloc/src/counter.rs) measures
the change in live requested bytes across each scratch allocation.
The driver checks this against the row count times the record size
and requires zero allocation calls during warmup and every timed trial. These
measurements exclude allocator overhead and process resident pages.

## Reproduce

Use Rust 1.94.0 on x86-64 Linux and Python 3.9 or later. Adjust
`dir` for `CARGO_TARGET_DIR` and choose an available CPU.

```sh
cargo +1.94.0 build --release --locked --manifest-path tools/noalloc/Cargo.toml \
    --example decoded_storage --example wide_storage
dir=tools/noalloc/target/release/examples
"$dir/decoded_storage" --check
"$dir/wide_storage" --check
python3 -B tools/noalloc/storage_oracle.py "$dir"
for i in 1 2 3 4 5
do
    cat /proc/loadavg
    taskset -c 4 "$dir/decoded_storage" --blocks > "blocks-$i.csv" || exit 1
done
python3 -B tools/noalloc/storage_blocks.py blocks-*.csv
nm -S --size-sort --radix=d -C "$dir/decoded_storage" | grep -E 'DecimalFast(32|64|128)::(packed|decoded)$'
objdump -d -C "$dir/decoded_storage"
```

## Code and stack

Rust 1.94.0, LLVM 21.1.8 and the standalone release profile produced
the following x86-64 sizes in bytes. GNU Binutils 2.44 reported the
symbol lengths. The local stack column includes six saved registers
(48 bytes) plus a 72-byte or 136-byte reservation in the disassembly.
It excludes the return address, caller storage and callees. Both
decoded paths share the same symbol. The scratch slice lives on the
heap. Code counts exclude called functions such as unpack and pack.

| Format | Packed code | Decoded code | Packed local stack | Decoded local stack |
| --- | ---: | ---: | ---: | ---: |
| BID32 | 398 | 1,451 | 120 | 184 |
| BID64 | 414 | 1,310 | 120 | 184 |
| BID128 | 431 | 1,360 | 120 | 184 |

## Timing

The runs used logical CPU 4 on a shared Linux x86-64 AMD EPYC 9V74
guest with five logical CPUs. The kernel reported 32 KiB of L1 data
cache, 1 MiB of L2 and 32 MiB of L3 for that CPU. Each block handles
8 KiB of input and 8 KiB of output in addition to 16 KiB of scratch.
This is a working-set comparison. No hardware cache events were counted.

Each process warms all three paths and times the six permutations of
their order for each width and pass count. Each path runs for at least
4 ms per sample. The times include all passes and output writes.
Allocation and input generation happen before timing. The
[summary script](../../tools/noalloc/storage_blocks.py) computes ratios
within each trial, takes the median of six trials per process, then
the median of five processes. Times are nanoseconds per input row.
Parentheses give the range of process medians for each ratio.

The one-minute load average at process launch ranged from 4.50 to
5.04. Contention affected individual samples. For example, the
16-pass Full timings for BID128 in the first process ranged from
39.48 to 484.81 ns per row. The ratios below come from paired
measurements, so they can differ from the ratios of the displayed
time medians.

| Format | Passes | Packed | Full | Block | Block / packed | Block / full |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Bid32 | 1 | 7.43 | 10.07 | 10.84 | 1.42 (1.22–1.61) | 1.01 (0.86–1.14) |
| Bid32 | 4 | 17.04 | 12.02 | 12.09 | 0.70 (0.67–1.45) | 1.05 (0.99–1.80) |
| Bid32 | 16 | 60.01 | 19.02 | 17.76 | 0.29 (0.28–0.31) | 0.95 (0.90–0.97) |
| Bid64 | 1 | 7.69 | 14.24 | 14.44 | 1.77 (1.51–1.79) | 1.00 (0.92–1.01) |
| Bid64 | 4 | 21.62 | 16.95 | 16.07 | 0.82 (0.69–0.91) | 0.93 (0.87–1.00) |
| Bid64 | 16 | 57.00 | 27.00 | 24.88 | 0.42 (0.37–0.43) | 0.84 (0.81–0.93) |
| Bid128 | 1 | 8.28 | 16.74 | 16.28 | 1.86 (1.61–1.99) | 0.93 (0.89–0.99) |
| Bid128 | 4 | 18.88 | 22.44 | 18.12 | 0.87 (0.75–1.03) | 0.79 (0.77–0.87) |
| Bid128 | 16 | 62.05 | 43.16 | 25.59 | 0.41 (0.35–0.44) | 0.57 (0.50–0.65) |

## Interpretation

With one pass, the median Block / packed ratio exceeded one for
every process and width. At four passes only BID64 favored Block
over Packed in all five processes. At 16 passes Block took less
time than both alternatives by every process median. The difference
from Full at 16 passes was smallest for BID32 and largest for BID128.

For independent repeated classification, a bounded decoded buffer
is worth testing before reserving a whole decoded column. Here it
used 1/4,608 of the Full scratch space. Keep the direct packed path
for a single pass. These observations cover one host and one mix
of raw words. They do not establish an optimal block size, a general
reuse threshold or arithmetic throughput.
