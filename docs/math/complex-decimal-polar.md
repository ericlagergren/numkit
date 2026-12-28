# Polar coordinates for complex decimals

With `alloc`, the [conversion methods](../../crates/numkit/src/pairs/decimal/functions.rs)
use the caller's precision and exponent range.

`to_polar_with(cx)` returns the nonnegative magnitude and principal
argument in radians. It computes both in the caller's context. Both
contribute flags even when a magnitude overflow prevents a result.

`Complex::from_polar_with(&radius, &angle, cx)` accepts a nonnegative
radius and a finite angle in radians. A negative nonzero radius returns
`Invalid`. Nonfinite inputs and negative radii fail before updating
flags. A radius of −0 is treated as +0. The angle's sign is preserved
at ±0. For other angles and zero radius, cosine and sine determine
the respective signs of the zero components. Both keep the radius's
quantum subject to the caller's exponent limits.

The trigonometric pair uses the full decimal exponent range and
nearest-even rounding with 24 guard digits plus twice the stored
fractional places of the angle. The extra places are capped at 512
and total precision is capped at `MAX_PRECISION`.
This helps preserve the small corrections to cos(θ) ≈ 1 and sin(θ) ≈ θ
near zero. Smaller corrections can still affect directed rounding.
The final products use the caller's context. Even for zero radius,
determining the signs can exceed the trigonometric work limit.

The [polar tests](../../crates/numkit/tests/complex_decimal_polar.rs)
check the two directions against [independent reference values](../../crates/numkit/tests/complex_decimal_polar.txt)
in four rounding modes. Regenerate using the [fixed-point series](../../tools/complex_decimal_polar.mjs)
at 360 and 540 decimal places.

```sh
node tools/complex_decimal_polar.mjs > crates/numkit/tests/complex_decimal_polar.txt
cargo test --locked --features alloc --test complex_decimal_polar
```
