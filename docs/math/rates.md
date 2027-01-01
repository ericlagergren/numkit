# Nominal and effective annual rates

For m equal periods per year, write j for the nominal annual rate and
i for the effective annual rate. Both are fractions. For example, a
nominal rate of 12% with monthly compounding gives

    (1 + 0.12/12)^12 − 1 = 0.126825030131969720661201.

Enable the `apd` feature of `numkit-finance` and import
`numkit_finance::ContextFinance` to use these methods on a `numkit::Context`.
The crate also exposes `effective_rate` and `nominal_rate` as free functions
that take a mutable context first.
Use `cx.effective_rate(&j, m)` to compute i. When the exact
intermediates fit the working budget, form the integer denominator
m^m and the decimal numerator (m + j)^m − m^m, then divide in the
destination context. This keeps the low digits of j even when adding
j/m to 1 at the destination precision would give 1. For larger powers
in a rounded context, the solver uses directed bounds on the transformation.

```rust
use numkit::{Context, Decimal};
use numkit_finance::effective_rate;

let mut cx = Context::new(24)?;
let annual = effective_rate(&mut cx, &Decimal::new(12, 2), 12);
assert_eq!(annual.to_string(), "0.126825030131969720661201");
# Ok::<(), numkit::InvalidContext>(())
```

Use `cx.nominal_rate(&i, m)` for the inverse. Its value is
m times the difference between the positive mth root of 1 + i and 1.
At i = −1 the result is −m. A rational root of a terminating decimal
must terminate, since the reduced denominator raised to the mth power
has only 2 and 5 as prime factors. The exact
[root test](roots.md) therefore settles every rational result.

For an irrational root, refine directed root bounds with outward-rounded
working arithmetic and transform both endpoints. The transformation is
increasing and preserves irrationality, so the result cannot be an exact
decimal or a rounding midpoint. Return only when both endpoints round to
the same representation, agree on the flags and signal inexactness. If
cancellation obscures the decision, double the working precision until
resolved or the allocator or context precision limit is reached.

## Limits and verification

Inputs must be finite, with j ≥ −m, i ≥ −1 and m a positive `u32`. NaNs
propagate. When exact intermediates exceed the direct budget in a rounded
context, both conversions switch to outward-rounded bounds and double
working precision as needed. The initial direct budget is the larger of
100,000 digits and four times the destination precision. Tiny-rate shortcuts
use binomial bounds.
Exhausting storage, `Context::MAX_PRECISION` or exponent capacity signals
`INSUFFICIENT_STORAGE`. An exact context rejects repeating quotients and
irrational roots with `INVALID_OPERATION`.

[The tests](../../crates/finance/tests/rates.rs) compute the forward
map independently using exact fractions and high-precision formulas, and
check each irrational inverse by raising two adjacent candidates and
their midpoint to the original power across all ten rounding modes.

```sh
cargo test --locked -p numkit-finance --features apd --test rates
```
