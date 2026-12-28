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
up to 640 working digits and 1,024 logarithmic series steps. The
auxiliary [J kernel](../math/bessel.md) allows up to 1,024
working digits. The methods rely on directed bounds in those kernels.
The implementation has no formal proof of correct rounding.

The [tests](../../crates/numkit/tests/real/bessel_second.rs) check [point brackets](../../crates/numkit/tests/bessel_second.txt),
[sampled windows](../../crates/numkit/tests/real/bessel_second_ranges.txt), true and false
contacts, order signs and work boundaries. For Y₀ on [10, 64] the
sampled extrema are both interior and the width after the Nicholson
intersection is below 0.51. Reproduce the [window samples](../../tools/bessel_second_ranges.py)
from the repository root with python-flint 0.9 installed.

```sh
python3 tools/bessel_second_ranges.py | diff -u crates/numkit/tests/real/bessel_second_ranges.txt -
cargo test --locked --features alloc --test real bessel_second::
```
