# Cartesian complex enclosures

With `alloc`, build a [`Complex<Ball<Decimal>>`](../crates/numkit/src/ball/complex.rs)
from independent real and imaginary balls. Each component contains every
point from its center minus its radius to its center plus its radius.
The four corners belong to the box. For example, a box centered at 3 + 4i
with radii 1 and 2 contains 4 + 6i.

```rust
use numkit::{Ball, Complex, Context, Decimal};

let z = Complex::new(
    Ball::new(Decimal::from(3), Decimal::ONE)?,
    Ball::new(Decimal::from(4), Decimal::from(2))?,
);
assert!(z.contains(&Complex::new(Decimal::from(4), Decimal::from(6))));
let mut cx = Context::new(16)?;
assert!(z.abs_with(&mut cx)?.contains(&Decimal::from(5)));
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Geometry

- `contains`, `contains_zero`, `contains_box` and `overlaps` compare
  both components exactly, without rounding endpoints. Touching counts.
  A nonfinite component excludes a point from every finite box.
- `conj` reflects the imaginary center, including its zero sign.
  It preserves both radii. Both signs of zero denote the same point.
- A box may cross either axis, span the negative real axis, or include
  the origin. Only the divisor in a quotient must exclude the origin.
  Square roots have explicit conventions for the negative real axis.

## Square roots and the branch cut

Use [`sqrt_with`](../crates/numkit/src/ball/complex/sqrt.rs) for the
principal square root. Its real part is nonnegative. On the negative
real axis the imaginary part is positive. The lower-side convention
`sqrt_lower_with` conjugates both the input and the result, so it
takes the negative imaginary value there. Off the cut the conventions
agree. The origin maps to zero.

The two signs of an imaginary zero select the same geometric point.
For example, at −4 + 0i and −4 − 0i, `sqrt_with` encloses 2i and
`sqrt_lower_with` encloses −2i. The scalar
[`Complex::try_sqrt`](../crates/numkit/src/pairs.rs) uses the zero
sign to select a side. Choose the corresponding box method explicitly.

A box meeting the cut from **below** contains both points below the
axis and points on the axis. With the principal convention, its
image therefore includes the upper value and reaches arbitrarily
close to the lower value. A closed output box must cover both, even
when the cut is just the top edge. The lower convention reverses this
rule. Crossing the cut makes both conventions span the gap. The output
can include zero even when no input has a zero square root.

### Component bounds

For t = |y|, write the upper-side square root of x + it as u + iv.
With r = √(x² + t²), both u and v are nonnegative and

```text
u² = (r + x)/2,    v² = (r − x)/2,    2uv = t.
```

At fixed t, a change in x alters r by at most the magnitude of the
change. Thus u is nondecreasing and v is nonincreasing in x. Both
are nondecreasing in t. On one side of the axis each component is
bounded by two extreme combinations of x and t. Negate the imaginary
range for the lower half-plane. If y ranges from c < 0 through d ≥ 0,
the smallest u is on the axis and the largest uses max(−c, d).
For the signed imaginary range take [−v(a, −c), v(a, d)], where a
is the leftmost x. Determine contact with the cut from the original
imaginary center and radius before using rounded endpoints.

At each extreme, compute the larger component L from L² = (r + |x|)/2.
For t > 0, the smaller component is t/(2L). This avoids subtracting
near-equal quantities for inputs close to the real axis. At t = 0
take the pair √|x| and zero. Near decimal exponent limits factor
√s out of L, with s = max(|x|, t), and calculate r/s by squaring
only the ratio of the smaller input magnitude to s. All steps round
outward at up to four extra digits. Final recentering retains known
component signs. Intermediate arithmetic limits propagate and an
unlimited context requires exact intermediate values.

The [tests](../crates/numkit/tests/complex_box_sqrt.rs) check 67
[Acb point enclosures](../crates/numkit/tests/complex_box_sqrt.txt)
and seven boxes at 1, 16 and 60 significant digits. Samples include
corners, edges and interior points. Other checks use exact integer
squares, a perturbation of 10⁻²⁵⁰ off the axis and decimal exponents
of ±9 × 10¹⁷. Regenerate with the
[Acb script](../tools/complex_box_sqrt.py) under python-flint 0.9.0.

```sh
python3 -B tools/complex_box_sqrt.py > crates/numkit/tests/complex_box_sqrt.txt
cargo test --locked --features alloc --test complex_box_sqrt
```

## Arithmetic and limits

Use `add_with` and `sub_with` for [direct real ball arithmetic](ball-arithmetic.md)
on each component. For `mul_with`, let the operands be a + bi and c + di.
The centers of ac − bd and bc + ad each use one final rounding of two
products. If two factors have centers u, v and radii r, s, the perturbation
of their product has magnitude at most |u|s + |v|r + rs. Add the two
product bounds and the error of the rounded component center upward.

`norm_sqr_with` encloses a² + b² and `abs_with` encloses its square root.
A component containing zero has a minimum square of zero. Keep the squared
modulus as an interval until after any square root or division. Recenter
the result as a real ball. If midpoint rounding would introduce negative
values in a modulus or squared modulus, move the center to the radius.
This puts the lower endpoint at zero and only increases the upper bound.

`div_with` uses (ac + bd) + (bc − ad)i over c² + d². A divisor containing
the origin raises `DIVISION_BY_ZERO` and gives `DivisionByZero`, even if
zero is a corner. A positive lower bound lost to underflow gives `Range`.
The numerator and denominator are bounded separately. This can widen
the result near zero. Using the same uncertain box as both operands
still covers independent draws.

The modulus and quotient calculations use full decimal exponent limits
and up to four extra significant digits internally. Directed rounding
establishes containment. The guard digits reduce excess width. Even when
the answer would fit, a temporary square or product can exceed these
limits. A center or radius outside the destination limits, or exhausted
arithmetic storage, can also prevent an answer. An unlimited context
requires exact arithmetic, including terminating endpoint quotients and
exact endpoint roots. Intermediate flags accumulate without changing the
caller's rounding mode or traps.

## Verification

[Tests](../crates/numkit/tests/complex_boxes.rs) compare stored bounds
with Gaussian rational corners and interior points. They check each
modulus bound by squaring it and comparing with an exact rational.
The [Acb generator](../tools/complex_boxes.py) places both components
of selected quotients and each input modulus strictly between adjacent
decimals at 80 fractional places. Both endpoints must belong to the
computed ball at 3, 16, 34 and 52 digits. Regenerate the
[reference cases](../crates/numkit/tests/complex_boxes.txt) with
python-flint 0.9.0.

```sh
python3 -B tools/complex_boxes.py > crates/numkit/tests/complex_boxes.txt
cargo test --locked --features alloc --test complex_boxes
```
