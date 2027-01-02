# Measured integer-order Bessel functions of the second kind

Use `x.bessel_y_at(n, p)` for Yₙ and `x.bessel_k_at(n, p)` for the
modified function Kₙ. Both methods take the strictly positive part of
an interval or ball. A measurement with no positive values is undefined.
Empty inputs stay empty.

| Measurement | Yₙ, n ≥ 0 | Kₙ |
| --- | --- | --- |
| 0 < a ≤ x ≤ b | Finite enclosure of all oscillations | [Kₙ(b), Kₙ(a)] |
| a ≤ 0 < b | Partial ray unbounded below | Partial ray unbounded above |

For negative n use K₋ₙ = Kₙ and Y₋ₙ = (−1)ⁿ Yₙ. For negative odd
orders, negate the whole Y enclosure, swapping the two endpoints or
reversing the ray. In particular, a lower bound becomes an upper bound.

## Bounding the integrals

For x > 0 and nonnegative integer n,
[DLMF 10.32.9](https://dlmf.nist.gov/10.32.E9) gives

```text
Kₙ(x) = ∫₀^∞ exp(−x cosh t) cosh(nt) dt.
```

The integrand is positive and decreasing in x. Thus Kₙ decreases, and
as x tends to zero from the right the integral diverges by monotone
convergence.

Yₙ can attain extrema strictly inside the measurement. Use the
Schläfli representation from [DLMF 10.9.7](https://dlmf.nist.gov/10.9.E7)
in the form Yₙ = A − B, with

```text
A(x) = (1/π) ∫₀^π sin(x sin θ − nθ) dθ
B(x) = (1/π) ∫₀^∞ (exp(nt) + (−1)ⁿ exp(−nt)) exp(−x sinh t) dt.
```

Here B is nonnegative and decreasing in x, and diverges as x tends
to zero from the right. Also |A| ≤ 1 and |A′| ≤ (1/π) ∫₀^π sin θ dθ
= 2/π < 2/3. For a ≤ x ≤ b, with a ≥ 0, take d = min(2, 2(b−a)/3).
Then A(x) ≥ A(a) − d and A(x) ≤ A(b) + d. Combining the first
inequality with B(x) ≤ B(a) for a > 0 gives a lower bound. Combining
the second with B(x) ≥ B(b) gives an upper bound. In summary,

```text
Yₙ(a) − d ≤ Yₙ(x) ≤ min(1, Yₙ(b) + d).
```

Use only the upper inequality for a = 0. For an interval or ball
reaching below zero use a = 0 in the width. Round the width and d
upward. At a positive singleton the padding vanishes.

When a > 0 and the upward width is at least one, also use Nicholson's
integral from [DLMF 10.9.30](https://dlmf.nist.gov/10.9.E30).

```text
Jₙ(x)² + Yₙ(x)² = (8/π²) ∫₀^∞ cosh(2nt) K₀(2x sinh t) dt.
```

Since K₀ is decreasing, the right side is at most its value at a.
Bound the left side at a by squaring directed scalar intervals, adding
the upper bounds and applying `sqrt_round` toward positive infinity.
Intersect the Schläfli enclosure with the resulting symmetric interval.
If an auxiliary bound fails, retain the Schläfli enclosure alone.
The result need not be the tightest possible range.

## Work and verification

Use |n| ≤ 64 and 1 through 256 significant output digits. Each required
positive endpoint must lie in [10⁻¹⁰⁰⁰, 64]. A true contact with zero
needs only the positive upper endpoint. Test contact on the original
measurement. Preserve interval endpoints and singleton balls, and
project other balls outward at p + 24 digits. If the upper endpoint
rounds up to 10⁻¹⁰⁰⁰ inexactly, it is outside the supported window.
An unsupported input or required scalar refusal gives `RealError::Limit`.

The [scalar Y and K kernels](../math/bessel-second.md) allow
up to 640 working digits and 2,016 logarithmic series steps. The
auxiliary [J kernel](../math/bessel.md) determines its series length
from the argument and working precision. These scalar kernels accept
larger arguments than the measurement methods. The methods rely on
directed bounds in those kernels.
The implementation has no formal proof of correct rounding.

The [tests](../../crates/numkit/tests/real/bessel_second.rs) check [point brackets](../../crates/numkit/tests/bessel_second.txt),
[sampled windows](../../crates/numkit/tests/real/bessel_second_ranges.txt), true and false
contacts, order signs and work boundaries. For Y₀ on [10, 64] the
sampled extrema are both interior and the width after the Nicholson
intersection is below 0.51. Reproduce the [window samples](../../tools/bessel_second_ranges.py)
from the repository root with python-flint 0.9 installed.

```sh
python3 tools/bessel_second_ranges.py | diff -u crates/numkit/tests/real/bessel_second_ranges.txt -
cargo test --locked --features real,solve --test real bessel_second::
```

## Cartesian Hankel enclosures

On the same positive real domain, use `x.hankel_1_at(n, p)` for
Hₙ⁽¹⁾ = Jₙ + i Yₙ, or `x.hankel_2_at(n, p)` for Hₙ⁽²⁾ = Jₙ − i Yₙ.
The same order, endpoint and precision limits apply. The methods
project the original input once for both components.

* `ComplexSetImage::Defined` holds a `Complex<Bounds>` rectangle.
* `ComplexSetImage::Partial` holds a `Complex<PartialRange>`. At zero
  contact with some positive inputs, the real part stays bounded and
  the imaginary part is a ray. Hₙ⁽²⁾ reverses that ray.
* Empty measurements give `Empty`. Entirely nonpositive measurements
  give `Undefined`.

The Cartesian product contains all values, including extrema between
the measured endpoints. It loses the correlation between J and Y.
Reflect the whole imaginary enclosure to conjugate the result. Negating
only one rounded endpoint would use the wrong direction.

### Real component

Evaluate a singleton directly with directed rounding. On [0, 1]
use the monotonicity of J. For a nonnegative integer n let
Tₙ = (x/2)ⁿ / n!. The alternating terms in the
[J series](../math/bessel.md) give 3Tₙ/4 ≤ Jₙ ≤ Tₙ.
For n ≥ 1 and x > 0 the ratio Tₙ₊₁ / Tₙ₋₁ = x² / (4n(n+1))
is at most 1/8. Thus 2Jₙ′ = Jₙ₋₁ − Jₙ₊₁ > 0, whereas J₀′ = −J₁ < 0.
Use the right limit at a clipped zero. Reflect the range for negative
odd orders.

On wider domains [DLMF 10.9.6](https://dlmf.nist.gov/10.9.E6) gives
Jₙ(x) as the average of cos(x sin θ − nθ) over [0, π]. Hence
|Jₙ| ≤ 1 and |Jₙ′| ≤ 2/π < 2/3. Enclose the positive part of the
argument in a ball at p + 24 digits, including midpoint rounding
in the radius r. Expand the directed midpoint bounds by 2r/3.
Intersect with [−1, 1] and, when available, the Nicholson bound used
for Y. At r ≥ 3 the expansion could never tighten these bounds,
so no midpoint value is needed.

The [Hankel tests](../../crates/numkit/tests/real/bessel_second.rs) check [individual points](../../crates/numkit/tests/hankel.txt)
and [interval and ball samples](../../crates/numkit/tests/real/hankel_ranges.txt) using the
independent continuation through complex K. Reproduce the
[windows](../../tools/hankel_ranges.py) with python-flint 0.9.

```sh
python3 -B tools/hankel_ranges.py | diff -u crates/numkit/tests/real/hankel_ranges.txt -
cargo test --locked --features real,solve --test real bessel_second::
```
