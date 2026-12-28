# Convert a BID column exactly

`Bid32::batch_to_fixed_exact` writes `Fixed32<S>`, and
`Bid64::batch_to_fixed_exact` writes `Fixed64<S>`. The output type sets
the scale, including negative scales. The methods use only core, work
in constant expressions and require no scratch storage from the caller.

```rust
use numkit::{Bid64, ConversionError, Fixed64, batch::BatchError};

let values = ["1.25", "-3", "0.005", "NaN"].map(|s| s.parse::<Bid64>().unwrap());
let mut cents = [Fixed64::<2>::from_raw(71); 4];
let result = Bid64::batch_to_fixed_exact(&values, &mut cents);
assert_eq!(result, Err(BatchError::Row { index: 2, error: ConversionError::Inexact }));
assert_eq!(cents.map(Fixed64::raw), [125, -300, 71, 71]);
```

A length mismatch leaves the entire output alone. Each row agrees
with `DecimalConvert::try_from_exact`. The first error ends the
conversion, preserving the failing slot and suffix. Signed zeros and
noncanonical finite BID coefficients representing zero become fixed zero.

## Why the block check works

In the [conversion kernel](../crates/numkit/src/interchange/batch_fixed.rs)
the desired biased exponent is `bias - S`. It must be in 0–191 for
BID32 or 0–767 for BID64. For any other value, even a matching set of
truncated bits cannot qualify. Subtraction uses a wide signed integer
so the whole `i16` scale range is safe.

A valid biased exponent starts with 00, 01 or 10. Checking all its bits
immediately below the sign rejects every steering prefix 11, infinity and
NaN. For a match, the remaining 23 or 53 bits encode a canonical magnitude
already at the output scale. Applying the sign uses a mask of 0 or −1.
The result `(magnitude ^ mask) - mask` fits the signed destination.

Only eight matching rows commit as a block. On a mismatch, inspect each
row individually. Eligible rows keep the cheap conversion. The others
use the same finite check and exact scale fit as the scalar API. This
also handles steered coefficients, changes of quantum and special values.
The tail uses the same row loop.

## Compare the public methods

Run the [benchmark](../crates/numkit/benches/batch_convert.rs) from
the repository root. Choose an available core and a target supported
by the host.

```sh
RUSTFLAGS="-C target-cpu=x86-64" taskset -c 4 \
    cargo +"$(cat rust-lint.txt)" bench --locked --bench batch_convert
```

Public converts every row with `try_from_exact`. Direct uses a scalar
check for the same compact exponent as the batch path, then calls
`try_from_exact` on a miss. Batch calls the new method. All three use
the same typed inputs, length check and output buffer. Setup, validation
and parsing are outside the timer. JPY uses the 21 yen rates from the
[December 2025 ECB sample](../crates/numkit/examples/data/ecb-dec-2025.csv).
The remaining columns use signed synthetic words. Compact has exponent
−2, rare changes every 127th row to −1, mixed changes every other row
to −1, and steered uses large canonical coefficients. The errors are
a signaling NaN at index 0, fractional cents at 509 and overflow at 1024.

The [raw totals](bid-batches.csv) group the driver's output by target,
width, case, length and seed. Each timing field lists 24 elapsed times
in ns, ordered by trial. Each method warms up for one eighth of the
trial call count, rounded up. All six method orders occur four times
per seed. The two seeds are 17 and 919. JPY replays the same data.
Each median below uses 48 observations. Times are ns per call, including
early returns. The last columns give the median paired direct/batch
time ratio and its median absolute deviation.

| Target | Bits, case | Rows | Public | Direct | Batch | Ratio | MAD |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| x86-64 | 32 jpy | 21 | 283.848 | 19.020 | 11.938 | 1.515 | 0.134 |
| x86-64 | 32 compact | 7 | 102.034 | 12.702 | 14.654 | 0.921 | 0.033 |
| x86-64 | 32 compact | 1024 | 13858.148 | 1112.574 | 226.125 | 3.933 | 0.297 |
| x86-64 | 64 jpy | 21 | 274.039 | 17.875 | 13.282 | 1.346 | 0.027 |
| x86-64 | 64 compact | 65537 | 897126.750 | 55877.000 | 25548.500 | 2.367 | 0.171 |
| x86-64 | 64 steered | 1024 | 13322.695 | 13647.520 | 13616.969 | 0.993 | 0.063 |
| x86-64-v3 | 32 compact | 1024 | 11657.402 | 724.492 | 101.562 | 7.155 | 0.129 |
| x86-64-v3 | 32 mixed | 1024 | 13404.609 | 7520.887 | 7946.570 | 0.944 | 0.035 |
| x86-64-v3 | 32 first | 1024 | 10.829 | 10.927 | 12.681 | 0.855 | 0.057 |
| x86-64-v3 | 32 middle | 1024 | 6818.260 | 641.374 | 105.975 | 6.044 | 0.260 |
| x86-64-v3 | 64 compact | 65 | 719.892 | 49.154 | 17.351 | 2.831 | 0.029 |
| x86-64-v3 | 64 rare | 1024 | 12848.578 | 1279.312 | 457.375 | 2.737 | 0.172 |
| x86-64-v3 | 64 last | 1025 | 13322.105 | 1259.711 | 319.977 | 4.039 | 0.168 |

The driver was compiled with rustc 1.100.1, LLVM 23.1.5 and `-O` against
a default-feature release library on base `c4a1a008` with this change.
Both used the indicated `target-cpu` setting. Measurements used CPU 4
on a shared Linux KVM guest reporting an AMD EPYC 9V74. Frequency and
contention varied. These are two builds on one machine. Native Arm and
hosts without AVX2 remain unmeasured.

Compared with the specialized direct check, the batch method helped
compact columns at 1,024 and 65,537 rows (2.311–7.155×), the JPY column
(1.346–1.618×) and rare misses (1.987–3.319×). At seven rows the direct
loop won. Mixed and all-steered results were close to the direct loop.
The general public conversion could be faster for entirely steered data
and errors at the first row.

For the same builds, `nm -C -S --radix=d` gave 641 and 881 bytes for
the scale-2 batch entry plus its row helper on x86-64, and 610 and 756
bytes on v3 (32-bit and 64-bit words respectively). A separate driver
taking the method address at 13 scales per width measured 335–641 bytes
for BID32 and 386–881 for BID64 across both builds. Scales outside the
quantum range drop the block path. These symbol totals exclude shared
conversion routines, alignment and caller code.
