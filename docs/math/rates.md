# Nominal and effective annual rates

For m equal periods per year, write j for the nominal annual rate and
i for the effective annual rate. Both are fractions. For example, a
nominal rate of 12% with monthly compounding gives

    (1 + 0.12/12)^12 − 1 = 0.126825030131969720661201.

Use `Context::effective_rate(&j, m)` to compute i. The implementation
forms the integer denominator m^m and the decimal numerator
(m + j)^m − m^m exactly, then divides in the destination context.
This keeps the low digits of j even when adding j/m to 1 at the
destination precision would give 1.

Use `Context::nominal_rate(&i, m)` for the inverse. Its value is
m times the difference between the positive mth root of 1 + i and 1.
At i = −1 the result is −m. A rational root of a terminating decimal
must terminate, since the reduced denominator raised to the mth power
has only 2 and 5 as prime factors. The exact
[root test](roots.md) therefore settles every rational result.

For an irrational root, transform both directed bounds with exact
arithmetic. The transformation is increasing and preserves irrationality,
so the result cannot be an exact decimal or a rounding midpoint.
Return only when both endpoints round to the same representation,
agree on the flags and signal inexactness. If cancellation obscures
the decision, double the working precision within the root budget.

## Limits and verification

Inputs must be finite, with j ≥ −m, i ≥ −1 and m positive. NaNs
propagate. Counts above 1024 exceed the root kernel's degree limit.
After handling one period, zero rates and the endpoints, cap the
destination precision for rounded contexts, alignment spans, powered
coefficient bounds and scaled root radicands at 100,000 digits each.
Arithmetic scratch space is additional. An exhausted budget gives
`INSUFFICIENT_STORAGE`. An exact context rejects repeating quotients
and irrational roots with `INVALID_OPERATION`.

[The tests](../../crates/numkit/tests/rates.rs) compute the forward
map independently using exact fractions. They check each irrational
inverse by raising two adjacent candidates and their midpoint to
the original power, then verifying all ten rounding modes.

```sh
cargo test --locked --features alloc --test rates
```
