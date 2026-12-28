# A runtime scale for unsigned decimals

Each `UScaled128` occupies 20 bytes and stores
`coefficient × 10^(-scale)`. Every `u128` coefficient and every `i32`
scale is valid. The extra four bytes compared with `UFixed128<S>` let
one slice hold balances with different decimal places.

## Choose the output scale at settlement

The quantity, quote and settlement can each use a different unit. For
example, 3.125 units at 4.20 give 13.125. A single half-even rounding
to cents gives 13.12.

```rust
use numkit::{ConversionError, Rounding, UScaled128};

fn settle(quantity: UScaled128, price: UScaled128, places: i32)
    -> Result<UScaled128, ConversionError>
{
    quantity.checked_mul_to(price, places, Rounding::HalfEven)
}
```

`checked_mul_to`, `checked_div_to`, `checked_mul_div_to` and `rescale`
use exactly the requested scale or return an error. The multiply-divide
path keeps all 256 product bits before division. Use `rescale_exact`
to reject a discarded fractional unit. Rounding can produce zero.

## Preferred scales

| Method | Preferred scale |
| --- | --- |
| `checked_add`, `checked_sub`, `checked_rem` | Finer of the two input scales |
| `checked_mul`, `checked_mul_exact` | Sum of the input scales |
| `checked_div`, `checked_div_exact` | Dividend scale minus divisor scale |
| `parse_exact`, `parse_round` | Scale in the input text |

Exact operations can remove trailing zeros when needed to fit. Division
can use additional places for a terminating answer. For a repeating
quotient `checked_div` keeps as many places as fit. For example, dividing
1.20 by 3 gives 0.40, while 1 divided by 8 gives 0.125. Remainder uses
truncation toward zero, even when the quotient would overflow.

The preferred scale is first limited to the `i32` range. A coefficient
can occupy 39 decimal digits, though some 39-digit integers exceed
`u128::MAX`. If fitting at 39 digits overflows, the implementation
retries at one coarser scale using the original value. This avoids
rounding twice. Fixed-size arithmetic bounds the work even when the
two scales differ by 4,294,967,295. Arithmetic, parsing and display use
`core`. Parsing scans the text once. Ordinary display uses exponent
notation for extreme scales. Explicit formatting precision can require
long output.

## Conversions and equality

Convert from `UFixed64<S>` or `UFixed128<S>` with `From`. Convert back
with `TryFrom` for exact results or `DecimalConvert::try_from_rounded`
to allow rounding. Negative nonzero values and subtraction below zero
return `Range`, even for rounding toward zero. A zero divisor returns
`DivisionByZero`.

Equality, ordering and hashing treat 1.20 and 1.2 as the same amount and
all zeros as equal. Use `parse_quantum` to reject a changed exponent or
a negative zero. The [tests](../../crates/numkit/tests/unsigned_scaled.rs)
check extreme scales, midpoint carries and integer reference values.

## Measure mixed instrument precisions

The [turnover example](../../tools/noalloc/examples/unsigned_turnover.rs)
settles four trade records with different quantity, quote and settlement
scales. One path dispatches the three input scales to one of four
`UFixed128` specializations. The other calls `UScaled128::checked_mul_to`
directly. Both paths check the same independently calculated amounts.

```sh
cargo +1.94.0 build --locked --release --manifest-path tools/noalloc/Cargo.toml --example unsigned_turnover
taskset -c 4 tools/noalloc/target/release/examples/unsigned_turnover
```

Use an available CPU and adjust the executable path if `CARGO_TARGET_DIR`
is set. Each trial processes 20,000 trades with half-even rounding. The
order alternates over 20 trials.

On a shared AMD EPYC 9V74 guest using Rust 1.94.0 in release mode,
ten processes ran on CPU 4 with other builds active. The one-minute load
average was 2.95 across five logical CPUs. Median times and ranges over
the ten process medians were as follows.

| Path | Median ns per trade | Range |
| --- | ---: | ---: |
| Dispatch to four `UFixed128` specializations | 69.71 | 68.32–92.22 |
| One `UScaled128` operation | 46.20 | 45.36–53.94 |

These timings include dispatch, extraction of the output coefficient
and the respective checked product kernels. They exclude parsing and
display. A workload with one compile-time scale can omit the dispatch
and can store each amount in 16 bytes.
