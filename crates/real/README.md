# numkit-real

Use this experimental workspace crate when you need a guaranteed interval
around a real expression and may want to refine it later. It depends on
[`numkit`](../../README.md) with `alloc` and works in `no_std` programs.

From the workspace root, run `cargo test --locked -p numkit-real`.
The package name uses a hyphen. Import it in Rust as `numkit_real`.

```rust
use numkit_real::{Real, RealError};

fn main() -> Result<(), RealError> {
    let side = Real::from(2).sqrt();
    let perimeter = Real::from(4) * side;
    assert_eq!(perimeter.enclose(3)?.to_string(), "[5.656, 5.657]");
    let finer = perimeter.enclose(30)?;
    assert!(!finer.is_singleton());
    Ok(())
}
```

## Read the result

`enclose(3)` promises an inclusive interval of absolute width at most
0.001. A large magnitude may need many more than three significant digits.
The evaluator prefers the requested grid when it can fit the result there.
It may return a singleton or endpoints with extra digits.

Build [expressions](src/lib.rs) from `i32`, `Rational`, `QuadraticSurd`,
finite `Decimal` via `try_from`, `Real::pi()` or `Real::e()`. Arithmetic,
`sqrt`, `exp`, `ln`, `sin` and `cos` defer evaluation. Angles use radians.
Clones share work during each evaluation pass. The [series](src/series.rs)
bound their remainders and arithmetic rounds endpoints outward.

## Certify a rounded result

Run the [balance example](examples/balance.rs) from the workspace root.

```sh
cargo run --locked -p numkit-real --example balance
```

The expression is 100 × exp(1/20), with an exact rational rate. Its
two-place display interval [105.12, 105.13] leaves the cent undecided.
`round_to::<Fixed64<2>>(Rounding::HalfEven, 128)` tests the unformatted
bounds first. At 16 working digits the bounds are [105.1271096376020,
105.1271096376028]. Both endpoints round to **105.13**. Monotonicity
certifies the same value for every point between them.

Use [the decision methods](src/decision.rs) for fixed scales, Numeric,
BID and DPD words or a decimal context. They require agreement on zero
sign as well as value. The lower endpoint supplies the output quantum.
Agreement alone cannot establish exactness, tininess or final status flags.
A destination context keeps its existing flags and traps.

`decide_round_to` and `decide_round_with` retain the last available bounds
and the evaluator's work report. At three working digits the example
stops with `Stop::Precision` and [104, 107]. The returned value is
`None`. Check the stopping reason before increasing the budget.

`sign` can stop as soon as the interval excludes zero. `compare` returns
bounds on the difference and can prove equality of a shared expression
once its domain is established. General equality can remain undecided.
[Tests](tests/decision.rs) exercise exact ties, cancellation, direct
rounding and the sign and decimal128 value of e^π − π^e.

## Handle an unsuccessful evaluation

| `RealError` | What to check |
| --- | --- |
| `Domain` | The evaluator established an invalid input, such as a negative square root. |
| `Unresolved` | The last interval was too wide or a domain test remained inconclusive. A denominator may still straddle zero. |
| `Limit` | Check precision arguments, depth and argument reduction. |
| `Arithmetic` | Inspect the underlying `ConversionError`. |

`enclose_with_limit(digits, limit)` sets a working budget in significant
digits. Precision doubles as needed up to that limit, 4,096 by default.
Repeated variables can widen the bounds even with shared evaluation.
A larger budget can help, but the evaluator cannot decide general equality.

Expressions allow 256 nested operations. Exponential and trigonometric
reduction must reach magnitude at most 1/2 in 32 halvings. Logarithm
reduction permits 64 square roots.
