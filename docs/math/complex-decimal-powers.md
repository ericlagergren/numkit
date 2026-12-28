# Principal powers of complex decimals

With `alloc`, [`powf_with` and `powc_with`](../../crates/numkit/src/pairs/decimal/functions/principal.rs)
accept a real or complex decimal exponent and a mutable `Context`.
A zero imaginary exponent, including −0, selects the real path. An
integral exponent that fits `i32` uses [`powi_with`](complex-decimal.md#integer-powers).
For a nonzero base, +0.5 uses `sqrt_with`.

| Base | Exponent | Result |
| --- | --- | --- |
| 0 | positive real | +0 + 0i |
| 0 | zero or nonreal | `Invalid` |
| 0 | negative real | `DivisionByZero` |
| −1 + 0i | i | exp(−π) + 0i |
| −1 − 0i | i | exp(π) − 0i |
| −4 − 0i | 0.5 | 0 − 2i |

Domain errors and nonfinite inputs leave flags unchanged.

## Evaluation

Write the exponent as p + iq and the principal logarithm of the base
as L + iθ. The radius is exp(pL − qθ) and the phase is pθ + qL.
For an axis base, form pθ in units of π using exact decimal arithmetic.
Reduce this part with `sin_pi` and `cos_pi` and rotate the resulting
vector by qL. When L = 0 the second rotation vanishes. A real exponent
on a diagonal also uses exact turns, multiplying by ±0.25 or ±0.75.
This prevents a small error in π from displacing a zero component.
For other inputs the products and their sum or difference round once
per coordinate of the logarithmic product.

A fresh nearest-even context uses the full exponent range and up to
24 + 2d extra digits, capped at `MAX_PRECISION`. The budget d estimates
the digits needed for phase reduction and cancellation.

- The span of a nonzero exponent component is the larger absolute
  value of its stored and adjusted decimal exponents. A zero has span 0.
- For a base of ±1 or ±i, d is the span of q plus the number of stored
  fractional places of p, counting none for an integer. The coefficient
  of p is limited to 99,898 digits to leave room for half-turn reduction.
- Otherwise, d sums both exponent spans and both base precisions,
  adding the absolute difference of the base's adjusted exponents when
  both coordinates are nonzero.

If d exceeds 256 or a work budget is exhausted, the call returns
`Range` with `INSUFFICIENT_STORAGE`. The scalar transcendental limits
still apply. Use finite precision for nontrivial transcendentals.
Overflow or full-range working underflow returns `Range`. The final
component products use the caller's mode and exponent range. Both
working and final flags accumulate. Very close cancellations can still
lose accuracy and directed results do not enclose the exact power.

## Reproduction

The [tests](../../crates/numkit/tests/complex_decimal_powers.rs) compare
[32 reference rows](../../crates/numkit/tests/complex_decimal_powers.txt)
at three precisions in four rounding modes. The independent
[generator](../../tools/complex_decimal_powers.mjs) uses integer
fixed-point series at 380 and 580 decimal places. Both runs must agree
after shortening each component to 100 digits with 05UP. Agreement
is a consistency check, without a proof of correct rounding.

```sh
node tools/complex_decimal_powers.mjs > crates/numkit/tests/complex_decimal_powers.txt
cargo test --locked --features alloc --test complex_decimal_powers
```
