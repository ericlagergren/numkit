# Unsigned fixed-point decimal storage

Use `UFixed256<S>` when a scaled balance or quantity can exceed
`u128::MAX`. It takes 32 bytes. The four unsigned words in `raw()` and
`from_raw` run from least to most significant. The represented range is
zero through `(2^256 − 1) × 10^(-S)`, in units of `10^(-S)`. Every
`i16` scale is valid. For example, `UFixed256::<2>::from_u128(125)`
stores 1.25. To store the integer 125, use `UFixed256::<2>::try_from(125)`.

## A reserve split between shareholders

A balance in 64 decimal places and share counts in 60 places each fit a
78-digit coefficient. Multiplying the balance by a large holder's stake
can take all 512 bits. Round down once after dividing by the total share
count. If more than one payout is rounded down, account for any balance
left over.

```rust
use numkit::{ConversionError, Rounding, UFixed256};

type Balance = UFixed256<64>;
type Shares = UFixed256<60>;

fn payout(balance: Balance, held: Shares, total: Shares) -> Result<Balance, ConversionError> {
    balance.checked_mul_div_to(held, total, Rounding::Down)
}
```

The [runnable example](../../tools/noalloc/examples/unsigned_share.rs)
checks the payout against integer floor division. The caller decides
whether a stake above the total is meaningful. A zero divisor returns
`DivisionByZero`. A coefficient above the destination maximum after
rounding returns `Range`. An input below zero returns `Range` even if it
would round to zero.

## Bounds and rounding

The [ratio kernel](../../crates/numkit/src/fixed/kernel.rs) aligns only one
operand. For a product of coefficients a and b divided by c, the decimal
shift is `OUT + C − A − B`. A positive shift expands the numerator.
Once it reaches 2^512, division by even the maximum c of 2^256 − 1
cannot produce a representable answer.

A negative shift of magnitude k expands the denominator to
`d = c × 10^k`. If d exceeds eight words the quotient is zero before
rounding. Compare the full numerator with `5 × c × 10^(k−1)` to detect
both ties and values above half. If this half also exceeds eight words,
rounding to nearest gives zero. At shifts of 155 or more the comparison
is settled because 10^155 exceeds twice the largest eight-word integer.
Scale gaps therefore never require unbounded powers of ten.

[Parsing](../../crates/numkit/src/literal/parse.rs) scans the input once.
It retains up to 78 coefficient digits, a guard digit and a bit recording
any remaining nonzero digits. Display streams padding zeros and can
produce tens of thousands of characters for extreme scales. Arithmetic
and parsing require only fixed-size workspace, and formatting itself
does not allocate. Conversions involving the arbitrary-precision
`Decimal` type require the `alloc` feature.

## Reproduce the timings

```sh
cargo +1.94.0 build --release --locked --manifest-path tools/noalloc/Cargo.toml --example unsigned_share
taskset -c 4 tools/noalloc/target/release/examples/unsigned_share
```

Use an available CPU and adjust the executable path if `CARGO_TARGET_DIR`
is set. The example rotates three paths over 21 trials of 20,000 payouts.
It excludes decimal parsing and formatting.

On a shared AMD EPYC 9V74 virtual machine with Rust 1.94.0 in release
mode, each process ran on CPU 4. Other builds were running, and the
one-minute system load average was 3.24 on five logical CPUs. The table
shows the median and range of ten process medians, in nanoseconds per
payout.

| Storage | Input coefficients | Median | Range |
| --- | --- | ---: | ---: |
| `UFixed128` | 39 digits | 131.80 | 122.95–171.63 |
| `UFixed256` | Same 39 digits | 119.37 | 115.19–164.11 |
| `UFixed256` | 78 digits | 139.20 | 131.38–183.20 |

The first two rows use identical balances and share counts. The third
uses larger operands and needs the full 512-bit product. The ranges
overlap, so the results provide a cost estimate for this workload and
do not establish a consistent speed advantage for either width.
