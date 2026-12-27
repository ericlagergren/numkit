# Elementary functions of complex decimals

Use a mutable `Context` with the [finite decimal functions](../../crates/numkit/src/pairs/decimal/functions.rs)
when the precision, exponent range or final rounding mode must be explicit.
The `alloc` feature is required.

## Principal values

For `z = x + i y`, `arg_with` returns `atan2(y, x)` in radians. This is
also the imaginary part of `ln_with`. The imaginary sign selects the
side of the cut even for zero.

| Input | Argument | Principal square root |
| --- | --- | --- |
| 4 + 0i | +0 | 2 + 0i |
| 4 − 0i | −0 | 2 − 0i |
| −4 + 0i | π | 0 + 2i |
| −4 − 0i | −π | 0 − 2i |

See [polar coordinates](complex-decimal-polar.md) for converting between
Cartesian components and a radius and angle.

At the origin, the argument follows the same table with real +0 in
place of 4 and −0 in place of −4. The square root has real +0 and copies
the imaginary zero sign. The logarithm fails with `DivisionByZero`.
Nonfinite components and the logarithm of zero are rejected before
updating the context.

## Intermediate precision

Composite formulas use nearest-even working precision with 24 extra
significant digits, capped at `MAX_PRECISION`, over the full Decimal
exponent range. The final components round in the caller's mode and
range. A small term below working precision can still decide the exact
rounding direction. Treat these staged results as approximations,
including when the final mode is directed.

- `exp_with` computes exp(x) and the sine and cosine of y before rounding
  the two products. At x = 7, y = 0.78 both products fit a maximum
  adjusted exponent of 2 even though exp(x) exceeds 1,000. On the real
  axis the exponential uses `exp_certified` and preserves imaginary zero.
- For `ln_with`, let b be the larger absolute component and a the smaller.
  On either axis use `ln_certified(b)`. For 0.5 ≤ b ≤ 1.5, form
  (b − 1)(b + 1) + a² with exact factors and a fused sum of products.
  Half of `ln_1p` of this displacement retains tiny real parts such as
  the approximately 5 × 10⁻⁵⁰¹ at 1 + 10⁻²⁵⁰i. Elsewhere use
  ln(b) + ln(1 + (a/b)²)/2. If the adjusted exponents differ by more
  than the working precision plus two, omit the correction, bounded
  above by (a/b)²/2.
- `sqrt_with` removes an even power of ten before forming the norm.
  The larger magnitude is t = √((|z| + |x|)/2). The smaller is
  |y|/(2t), avoiding subtraction of nearly equal terms. On either
  axis the scalar square root handles rounding directly, with the
  mode reflected before negating a result.

Working conditions and both final component flags accumulate without
changing traps or settings. Overflow, including saturation, returns
`Range`. Final underflow can produce a subnormal or signed zero. A
working underflow in the full exponent range returns `Range` because
the intermediate may have lost necessary information. Scalar work
limits, including the 100,000-place transcendental budget, return
`Range` with `INSUFFICIENT_STORAGE`. `Context::UNLIMITED` supports
exact basic arithmetic and rejects irrational square roots as `Invalid`.
Use finite precision for nontrivial transcendental values.

## Integer powers

[`powi_with(n, cx)`](../../crates/numkit/src/pairs/decimal/power.rs)
accepts any `i32`. A nonzero base to power zero gives one. A zero base
to a positive power gives two positive zeros. Zero to power zero returns
`Invalid`, and a negative power of zero returns `DivisionByZero`. These
domain errors and nonfinite inputs leave flags unchanged.

A reciprocal uses `div_with` and a square uses `mul_with` directly.
For larger powers, invert first if n is negative. Scan the remaining
bits of |n| after the leading one, squaring at each bit and multiplying
by the base for each set bit. This takes at most 31 squares and 30 extra
products. Intermediate components use nearest-even rounding with 24
extra digits up to `MAX_PRECISION`. Both final components use the
caller's context, including for n = 1. Cancellation or repeated squaring
can amplify intermediate errors. Directed rounding of the final values
does not provide an enclosure of the mathematical power.

An exact context requires a terminating reciprocal. Working overflow
or underflow returns `Range`. The [tests](../../crates/numkit/tests/complex_decimal_powi.rs)
compare signed powers against repeated Gaussian integer products and
exact integer denominators before scalar division.
See [principal powers](complex-decimal-powers.md) for real and complex
exponents, signed cuts and guard limits.

## Checks

The [tests](../../crates/numkit/tests/complex_decimal_functions.rs) compare
each component to both ends of an independent [Acb enclosure](../../crates/numkit/tests/complex_decimal_functions.txt).
The endpoints agree after rounding at 7, 34 and 68 significant digits
in four modes. Regenerate with python-flint 0.9.0 and FLINT 3.6.0 from
the repository root.

```sh
python3 tools/complex_decimal_functions.py > crates/numkit/tests/complex_decimal_functions.txt
```
