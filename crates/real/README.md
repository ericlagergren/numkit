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

## Choose the input contract

- A finite `Decimal`, `Rational` or `QuadraticSurd` denotes one exact
  number. A `Real` can refine bounds by recomputing from these inputs.
- A caller providing a `ComputableReal` implementation must guarantee that
  every successful `enclose(d)` contains the same point with absolute width
  at most 10⁻ᵈ. Successive intervals need not be nested. Return an error
  when unable to certify that contract. A consumer cannot verify the
  underlying point from the endpoints alone.
- Use [`RealSet`](src/sets.rs) for a measured interval or ball. Every
  point in the input remains possible. Retain that source for each retry.
  `bounds_at(p)` rounds outward at **p significant digits**. A measurement
  of [1.24, 1.25] still spans two cent values at any precision.

### Measured sets

`square_at(p)` uses one variable. For [−2, 3] it gives [0, 9].
`product_at(&other, p)` takes independent values and can give [−6, 9]
even when both inputs refer to the same object. Cloning or sharing a point
expression does not establish dependency in interval arithmetic either.

`sqrt_at(p)` uses the nonnegative part and `quotient_at(&other, p)` excludes
zero divisors. Match on `SetImage` before using a result.

| Result | Guarantee |
| --- | --- |
| `Empty` | No input tuples exist. |
| `Undefined` | Input tuples exist, but none are valid. |
| `Defined(bounds)` | Every tuple is valid and the bounds enclose all outputs. |
| `Partial(range)` | Both valid and invalid tuples exist. The range encloses every valid output, possibly as two unbounded rays. |

For example, [2, 4] / [−3, 6] at precision two gives the partial range
(−∞, −0.66] ∪ [0.33, +∞). Dividing by [0, 0] is undefined. When rounding
alone introduces a zero divisor, the operation returns
`Err(RealError::Unresolved)`. Increasing precision can resolve that case.

These [V1 operations](tests/sets.rs) evaluate one step at a time.
They do not build a lazy graph, automatically track repeated variables,
or propagate domain information through further operations. Treating an
output interval as a new input admits every point of the enclosure and
loses the original domain history. For a retry, start at the measurement.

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
