# Parse, convert and pack a payment column

The [host example](../tools/noalloc/examples/batch_payments.rs) times a column from borrowed decimal
strings and preconstructed four-place rates to a packed byte buffer and
cumulative offsets. Its three passes use `Fixed64<2>::batch_parse_exact`,
`batch_mul_to` with half-even rounding back to cents, and `batch::format`.
An error stops that pass and skips subsequent passes. For example, a
multiplication overflow leaves the parsed column complete, the converted
prefix valid and both formatting buffers untouched.

Run these commands from the repository root. The first build uses numkit’s
default core-only configuration. The other two enable `alloc` and `std`,
respectively. The host driver itself always uses std.

```sh
cargo run --release --locked --manifest-path tools/noalloc/Cargo.toml --example batch_payments
cargo run --release --locked --manifest-path tools/noalloc/Cargo.toml --example batch_payments --features count
cargo run --release --locked --manifest-path tools/noalloc/Cargo.toml --example batch_payments --features numkit/std
```

## Controls

The scalar path also traverses the column three times. It uses
`parse_exact`, `checked_mul_to` and a reusable 21-byte string for each
`Display` field. It checks the field length before copying to the same
packed layout. Both paths write identical intermediate arrays, bytes and
offsets. The allocation counter covers calls to both paths, including
warmup. Generating the inputs, deriving the oracle, allocating the reused
storage and emitting CSV happen outside the measured calls.

The generator uses seed 917203, signed integer cents, exact exponents,
padded 21–22-byte fields, trailing zeros and positive conversion rates.
Four rows in every 31 test half-cent ties with positive and negative
inputs and even and odd floor quotients. The oracle computes products in
`i128` with Euclidean division by 10,000 and constructs text from integer
digits. Each build checks 1,439 cases against that oracle before timing.
These include an empty column, successful runs, and invalid syntax,
inexact input, product overflow and insufficient capacity at every row
of the selected lengths through 72, plus first, middle and final rows
at 1,024 and 65,537. Every check includes unwritten sentinels.

## Timing

Every reported latency covers one complete call on the indicated input.
Each pair repeats both methods equally often, alternating which runs
first. Repetitions are the ceiling of 131,072 divided by the number of
parsed fields (including a failing field), capped at 4,096. The CSV
reports the median nanoseconds for each method across 21 pairs, the
median paired scalar time divided by batch time, its median absolute
deviation, total allocator calls, reused buffer storage and the peak
additional live bytes across warmup and timing. Buffer sizes are requested
heap bytes, excluding allocator metadata.

## Sample run

Compiled with Rust 1.100.1 and LLVM 23.1.5 using Cargo’s release
profile and the default x86-64 target. Each binary ran three times on
logical CPU 4 of a shared five-vCPU AMD EPYC 9V74 Linux KVM guest, rotating
the build order. The CPU reports AVX2 and AVX-512 VBMI2. In this build
only `std` enables runtime parser feature detection. Both methods within
a build use the same parser. These results do not establish performance
on other CPUs or distinguish the effects of individual instructions.

Successful calls below use the exact output capacity. The per-row times
are medians of three runs, each using the median column latency divided
by the number of payments. The ratio and range use the three
run medians of paired scalar / batch times. MAD is the median of the
three within-run median absolute deviations of those ratios.

| Build | Payments | Scalar ns/row | Batch ns/row | Ratio | Range | MAD |
|---|---:|---:|---:|---:|---:|---:|
| core | 7 | 67.6 | 53.4 | 1.29× | 1.29–1.44 | 0.054 |
| core | 65 | 72.9 | 49.4 | 1.48× | 1.42–1.49 | 0.037 |
| core | 1,024 | 73.7 | 52.8 | 1.40× | 1.38–1.43 | 0.144 |
| core | 65,537 | 83.3 | 58.1 | 1.40× | 1.40–1.43 | 0.083 |
| alloc | 7 | 72.9 | 51.8 | 1.40× | 1.34–1.41 | 0.114 |
| alloc | 65 | 71.8 | 50.0 | 1.44× | 1.43–1.49 | 0.052 |
| alloc | 1,024 | 74.3 | 52.2 | 1.47× | 1.44–1.57 | 0.085 |
| alloc | 65,537 | 80.9 | 57.9 | 1.39× | 1.37–1.40 | 0.042 |
| std | 7 | 65.8 | 45.9 | 1.47× | 1.43–1.49 | 0.042 |
| std | 65 | 69.4 | 48.1 | 1.42× | 1.41–1.44 | 0.033 |
| std | 1,024 | 68.0 | 47.2 | 1.45× | 1.43–1.47 | 0.023 |
| std | 65,537 | 80.1 | 58.7 | 1.37× | 1.36–1.38 | 0.022 |

On 1,024-row calls that stop early, the work depends on the failed
stage and its zero-based position. Each cell shows the range of median
paired ratios across all nine runs.

| First failure | 0 | 512 | 1,023 |
|---|---:|---:|---:|
| Malformed field | 0.99–1.01 | 0.98–1.02 | 0.96–1.04 |
| Fraction of a cent | 0.98–1.01 | 0.98–1.03 | 0.86–1.03 |
| Product overflow | 0.99–1.05 | 0.99–1.02 | 0.98–1.03 |
| One byte short | 0.98–1.02 | 1.08–1.29 | 1.39–1.50 |

The batch method was faster on complete columns in every measured run.
Parse failures and product overflows usually took similar times. The
widest spread occurred on a final inexact field. A late capacity error
can still benefit from packing the preceding rows.

## Storage

All three builds recorded zero allocator calls and zero additional peak
live bytes during the measured operations. For N payments, preallocated
output storage matched 16N bytes for the two cents arrays, 8(N + 1) for
offsets, the destination capacity and 21 bytes for the scalar staging
string. At 65,537 rows this was 2,245,462 bytes including 672,545 bytes
of packed text. Input strings, rates and oracle results are separate.

The x86-64 function prologues showed estimated individual stack frames of
136 bytes for the scalar caller and 104 for the batch caller. The
`parse_exact` estimate was 280 bytes with core and alloc or 328 with std.
`batch_mul_to` and `batch::format` used 1,368 and 200 bytes respectively.
These estimates count register pushes and the initial stack adjustment
in `objdump -d -C`. They exclude nested calls and return addresses. Total
stack high-water usage was not measured.

The formatter uses the existing 200-byte two-digit table with no new
runtime table setup. GNU `size -A` reported whole-binary `.rodata` sizes
of 42,092, 42,172 and 42,492 bytes for core, alloc and std respectively.
This section includes the host driver and the Rust runtime.
