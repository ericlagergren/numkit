# Nullable invoice columns

The [host example](../tools/noalloc/examples/invoice_columns.rs) converts
a pair of borrowed text columns to a EUR statement. Each valid row gives
a signed foreign amount and a quote in foreign units per euro. Parse both
exactly, divide directly to cents with ties to even, and pack the two-place
results without separators. Return the original row offsets, valid count
and sum of the rounded cents in an `i128`. A null stores no bytes, so its
end offset repeats the previous one.

## Implementations

* **Scalar** checks each row, calls `parse_exact` twice, then
  `checked_div_to` and writes `Display` directly into the output slice.
* **Runs** finds each contiguous valid run. It calls `batch_parse_exact`
  on both slices, `batch_div_to` and `batch::format`, then rebases the
  offsets into the full output. Each run reuses the same scratch buffers.
* **Compact** copies the valid string references into two dense columns,
  calls the same three batch operations once per column pair, and restores
  the original offsets in place. Scatter in reverse order because every
  output index is at least the compact index of the same row.

The timer includes the mask scans, reference copies, reductions and
offset work. Compact / runs measures the net time trade-off between
compacting and making several batch calls. It cannot isolate the time
spent copying pointers. This is an example with one validity byte per
row. The timings do not cover decoding an Arrow bitmap or handling
malformed **valid** rows.

## Reference data

The [integer oracle](../tools/noalloc/examples/invoice_columns/input.rs)
starts from 63 [archived ECB quotes](../crates/numkit/examples/data/ecb-dec-2025.csv)
for USD, JPY and GBP. Four amounts per quote plus four synthetic ties
at a rate of two make a 256-line cycle. The two wider formats also run
the original [single-line workload](../tools/kernels/workloads.rs)
before measurement. To fit all three widths, replace 9,000,000 with
90,000 in every timed cycle. The other amounts remain 12,345.6789,
−18.20 and zero.

For amount A in ten-thousandths and rate R in millionths, the exact
cent value is 10,000 A / R. The oracle forms the Euclidean quotient q
and remainder r in signed 128-bit integers, adding one when 2r > R or
when 2r = R and q is odd. It formats the magnitude by integer division
and remainder by 100. Even 65,549 copies of the largest line total
less than 10¹² cents.

Dense has no nulls. Scattered skips every eighth row. Clustered skips
16 consecutive rows per 128 and truncates the last group to keep the
same null count. The two nullable cases consume identical valid lines
in the same order, 225 of 257 and 57,356 of 65,549. Null payloads rotate
between invalid amount, invalid rate and division by zero. Each path
checks all output bytes, all offsets including nulls, the count and
the cent total against the oracle outside timing. Extra cases include
empty, all-null and short columns around both grouping boundaries.

## Storage

The [counting allocator](../tools/noalloc/src/counter.rs) measures the
change in live requested bytes while constructing each worker. Inputs,
the oracle and the other workers are excluded. The [driver](../tools/noalloc/invoice_columns.py)
checks each byte count independently. On this 64-bit host, the output
uses 24N bytes plus 8(N+1) bytes for offsets. Runs adds three full-width
arrays of N numbers. Compact adds two more arrays of N borrowed strings,
each string slice occupying 16 bytes. Both provision for a dense input.
These are requested heap bytes, excluding allocator overhead and stack.

| Bits | Rows | Scalar | Runs | Compact |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 257 | 8,232 | 11,316 | 19,540 |
| 64 | 257 | 8,232 | 14,400 | 22,624 |
| 128 | 257 | 8,232 | 20,568 | 28,792 |
| 32 | 65,549 | 2,097,576 | 2,884,164 | 4,981,732 |
| 64 | 65,549 | 2,097,576 | 3,670,752 | 5,768,320 |
| 128 | 65,549 | 2,097,576 | 5,243,928 | 7,341,496 |

## Reproduce

Run from the repository root with Rust 1.94.0 and Python 3.9 or later.
Choose an available CPU and a new filename for the optional raw samples.

```sh
cargo +1.94.0 build --release --locked --manifest-path tools/noalloc/Cargo.toml --example invoice_columns
exe=tools/noalloc/target/release/examples/invoice_columns
"$exe" --check
taskset -c 4 python3 tools/noalloc/invoice_columns.py "$exe" --save invoice-trials.csv
```

## Measurement

Five fresh processes each warm the three paths once and then rotate
their order across three trials so each occupies each position once.
A trial repeats a 257-row column 128 times or a 65,549-row column once.
The first three columns after the mask report **million input rows per
second**, counting nulls. Time ratios use the same trial and input on
both sides. Values below one favor the numerator. Each entry is the
median of the five process medians. Parentheses give their minimum and
maximum, describing observed variability on this shared host.

On Linux x86-64, these measurements used a release build of
`4acdcb4db` plus the example, Rust 1.94.0, the default numkit features
and no extra Rust flags. Processes were pinned to logical CPU 4 of an
AMD EPYC 9V74 guest. The one-minute load average at launch ranged from
3.03 to 3.33. The 810 timed observations (270 groups of three) and
their preflight checks recorded **zero allocator calls** and no increase
in live requested bytes during the operations.

| Bits | Rows | Mask | Scalar | Runs | Compact | Runs / scalar | Compact / scalar | Compact / runs |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 257 | Dense | 7.04 | 9.39 | 9.08 | 0.77 (0.70–0.79) | 0.77 (0.66–0.84) | 1.03 (1.00–1.04) |
| 32 | 257 | Scattered | 8.03 | 10.24 | 10.56 | 0.80 (0.70–0.83) | 0.77 (0.72–0.79) | 0.97 (0.87–0.99) |
| 32 | 257 | Clustered | 8.10 | 10.46 | 10.46 | 0.77 (0.71–0.78) | 0.78 (0.72–0.79) | 1.01 (0.99–1.02) |
| 32 | 65,549 | Dense | 7.12 | 9.30 | 9.10 | 0.76 (0.71–0.87) | 0.78 (0.76–0.85) | 1.02 (0.87–1.09) |
| 32 | 65,549 | Scattered | 8.04 | 10.33 | 10.56 | 0.82 (0.77–0.87) | 0.79 (0.77–0.92) | 0.99 (0.83–1.03) |
| 32 | 65,549 | Clustered | 8.05 | 10.69 | 11.38 | 0.75 (0.55–0.79) | 0.70 (0.60–0.79) | 1.01 (0.97–1.08) |
| 64 | 257 | Dense | 8.39 | 11.01 | 11.71 | 0.75 (0.74–0.85) | 0.74 (0.64–0.79) | 1.04 (0.86–1.13) |
| 64 | 257 | Scattered | 9.41 | 12.49 | 12.73 | 0.79 (0.75–0.83) | 0.80 (0.64–0.82) | 0.98 (0.89–0.99) |
| 64 | 257 | Clustered | 8.47 | 11.08 | 10.89 | 0.77 (0.76–0.80) | 0.77 (0.68–0.99) | 1.03 (0.85–1.35) |
| 64 | 65,549 | Dense | 7.22 | 9.57 | 9.25 | 0.76 (0.63–0.78) | 0.78 (0.66–0.80) | 1.04 (1.02–1.07) |
| 64 | 65,549 | Scattered | 8.28 | 10.57 | 10.62 | 0.79 (0.74–0.81) | 0.78 (0.72–0.79) | 0.98 (0.93–0.99) |
| 64 | 65,549 | Clustered | 8.31 | 10.72 | 10.55 | 0.78 (0.57–0.79) | 0.79 (0.60–0.91) | 1.01 (1.01–1.04) |
| 128 | 257 | Dense | 7.04 | 8.98 | 8.94 | 0.78 (0.77–0.80) | 0.79 (0.75–0.94) | 1.01 (0.98–1.22) |
| 128 | 257 | Scattered | 8.10 | 9.78 | 10.24 | 0.83 (0.82–1.06) | 0.80 (0.78–0.85) | 0.95 (0.80–0.98) |
| 128 | 257 | Clustered | 8.08 | 10.10 | 10.23 | 0.79 (0.78–0.90) | 0.79 (0.78–0.97) | 0.99 (0.88–1.00) |
| 128 | 65,549 | Dense | 7.07 | 8.98 | 8.75 | 0.79 (0.78–0.91) | 0.81 (0.80–0.83) | 1.00 (0.97–1.05) |
| 128 | 65,549 | Scattered | 8.13 | 9.67 | 9.99 | 0.84 (0.82–0.98) | 0.81 (0.78–0.81) | 0.97 (0.91–0.97) |
| 128 | 65,549 | Clustered | 8.08 | 10.02 | 9.90 | 0.79 (0.79–0.83) | 0.82 (0.81–0.96) | 1.03 (0.99–1.22) |

## Choosing a path

On these inputs, batching valid runs took 75–84% of scalar time by
paired median. Of the 90 process medians, only one favored the scalar
loop. Use runs first when scratch space matters. With scattered nulls,
compaction reduced median time by another 1–5% across the six cases.
Its extra two arrays cost 2,097,568 bytes at 65,549 rows. In the
Fixed32 case at that size the range crossed one. For dense and
clustered inputs the median time difference between the batch paths
was within 5%. Measure with the expected null pattern and hardware
before choosing to copy the references.
