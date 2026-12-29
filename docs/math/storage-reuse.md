# When does decoding a BID column pay off?

The [decoded storage experiment](decoded-storage.md) times classification
after decoding. This follow-up starts with packed input, counts the
cost of producing the decoded column and finishes with canonical BID
output. Both approaches read the same raw words in the same order.

## Independent checks

The [Python oracle](../../tools/noalloc/storage_oracle.py) uses only the
standard library. It sends expected values to the two private Rust
examples and checks that the executables processed every row.

For [wide storage](wide-storage.md), Python converts signed integers to
64 bytes and tries to encode each in 32 bytes. The inputs include powers
of two, their negative counterparts, low-bit masks and seeded signed
256-bit and 512-bit integers. Each coefficient is tested at five runtime
scales, including both `i32` limits. The fixed layout is checked at both
`i16` limits. Of 17,935 rows, 8,970 fit and 8,965 must fail narrowing.
The accepted rows must recover every coefficient word and the stored
scale on widening. These are exact conversions with no rounding flags.

For BID, Python splits the sign and combination field and reconstructs
the decimal tuple by integer division and remainder. It independently
encodes canonical words. Each width has 4,524 inputs covering seeded
raw bits, all six-bit prefixes after the sign, both ends of the quantum
range, signed zeros, trailing zeros, infinities and quiet and signaling
NaNs. Cases straddle the largest canonical coefficient and diagnostic.
The Rust example checks the sign, class, exponent, coefficient or
payload, and canonical packed word.

Python's `decimal.Context` computes both x + 1 and x + x with the
format's precision and exponent bounds, clamping and ties to even.
The Rust example checks the result bits and complete set of flags after
repacking the operands. The 27,144 additions cover exact, rounded,
inexact, subnormal, invalid operation and overflow cases. Arithmetic
is still performed by BID. The decoded layouts have no arithmetic kernel.

## Reproduce

Use Python 3.9 or later and adjust the executable path and CPU number
for the host.

```sh
cargo +1.94.0 build --release --locked --manifest-path tools/noalloc/Cargo.toml \
    --example wide_storage --example decoded_storage
dir=tools/noalloc/target/release/examples
"$dir/wide_storage" --check
"$dir/decoded_storage" --check
python3 tools/noalloc/storage_oracle.py "$dir"
for i in 1 2 3 4 5
do
    taskset -c 3 "$dir/decoded_storage" --reuse > "trial-$i.csv" || exit 1
done
```

## Workload

The [paired comparison](../../tools/noalloc/examples/storage/reuse.rs)
makes 1, 4 or 16 passes over the sign, class and quantum fields.
The packed path scans with the public accessors and writes each word's
canonical encoding. The decoded path unpacks once into a temporary
column, scans the fields directly and repacks once into its output.
Every pass produces an observable checksum. The driver checks the sums
before timing and compares every key and output word after timing.

The input is the same seeded stream of raw words as in the earlier
comparison, including redundant encodings. Columns contain either 128
rows or 36 MiB of packed data. The larger inputs have 9,437,184 BID32,
4,718,592 BID64 or 2,359,296 BID128 rows. The decoded path needs 72 MiB
of temporary storage for those inputs. Both paths write a 36 MiB output.
All buffers are preallocated and reused. The timer includes writing the
temporary and final columns and excludes allocation and input generation.

Each process warms both paths, alternates their order for four paired
trials and runs each side for at least 4 ms. Times below are nanoseconds
per **input row for the entire operation**. Divide decoded time by packed
time within each pair. The table reports medians of five process medians,
with the range of process medians for the ratio. A ratio below one
favors decoding.

## Results

Rust 1.94.0, Linux x86-64, AMD EPYC 9V74 guest, logical CPU 3. The
one-minute load average at process launch ranged from 2.37 to 3.99.
Individual samples varied widely under load. For example, packed
BID128 on the large input at 16 passes ranged from 52 to 432 ns per
row in the first process.

| Format | Input | Passes | Packed | Decoded | Decoded / packed |
| --- | --- | ---: | ---: | ---: | ---: |
| Bid32 | 128 rows | 1 | 4.78 | 7.79 | 1.64 (1.52–1.68) |
| Bid32 | 128 rows | 4 | 11.72 | 8.85 | 0.74 (0.70–0.86) |
| Bid32 | 128 rows | 16 | 39.46 | 14.40 | 0.38 (0.34–0.38) |
| Bid32 | 36 MiB | 1 | 8.95 | 13.89 | 1.38 (1.27–1.53) |
| Bid32 | 36 MiB | 4 | 21.25 | 13.16 | 0.68 (0.58–0.72) |
| Bid32 | 36 MiB | 16 | 79.49 | 23.49 | 0.31 (0.30–0.33) |
| Bid64 | 128 rows | 1 | 6.16 | 13.74 | 2.47 (1.83–2.85) |
| Bid64 | 128 rows | 4 | 12.02 | 14.34 | 1.17 (0.92–1.27) |
| Bid64 | 128 rows | 16 | 48.27 | 26.80 | 0.50 (0.43–0.57) |
| Bid64 | 36 MiB | 1 | 8.67 | 15.04 | 1.73 (1.65–2.00) |
| Bid64 | 36 MiB | 4 | 17.44 | 17.85 | 1.00 (0.87–1.04) |
| Bid64 | 36 MiB | 16 | 89.73 | 39.45 | 0.46 (0.30–0.54) |
| Bid128 | 128 rows | 1 | 8.71 | 15.66 | 1.80 (1.73–2.59) |
| Bid128 | 128 rows | 4 | 14.39 | 18.10 | 1.07 (0.87–1.32) |
| Bid128 | 128 rows | 16 | 62.94 | 23.57 | 0.46 (0.44–0.56) |
| Bid128 | 36 MiB | 1 | 10.99 | 20.65 | 2.00 (1.68–2.12) |
| Bid128 | 36 MiB | 4 | 25.52 | 29.00 | 1.07 (0.87–1.60) |
| Bid128 | 36 MiB | 16 | 79.20 | 62.03 | 0.69 (0.69–0.97) |

## Recommendations

Keep BID packed for a single classification pass. At four passes,
only BID32 favored decoding in every process at both sizes. The other
four-pass ranges straddled one. At 16 passes the decoded path took
less time by every process median. A private decoded scratch column
is worth testing for repeated classification when twice the packed
input size is available as workspace. A single scan that computes
several answers at once would change the comparison. The
[bounded scratch comparison](storage-blocks.md) tests whether the
same passes can use a 16 KiB buffer.

Keep the 256-bit fixed and runtime-scale layouts for columns that fit.
The [large scans](wide-storage.md#scan-sizes-and-timing) took 2.81 times
as long for fixed and 2.26 times as long for runtime scale at 512 bits
by median paired ratio. Reserve the wider records for applications
that need their range, such as retaining coefficients before checked
narrowing. They remain experimental storage layouts. Arithmetic,
rounding and condition reporting at 512 bits still need separate work.

These results do not establish an exact reuse threshold or justify new
public decimal types. They cover one processor and one mix of raw words.
The snapshots of layout, code size and local stack use in the
[wide](wide-storage.md#layout-and-generated-code) and
[decoded](decoded-storage.md#code-and-stack) studies are build-specific.
