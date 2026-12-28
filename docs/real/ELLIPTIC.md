# Complete elliptic integrals on measurements

Use the parameter m, equal to the squared modulus when the modulus is
real. Negative parameters are valid. Both integrals run from θ = 0 to
π/2, with d = 1 − m sin²θ.

| Method | Integrand | Real domain | Direction |
| --- | --- | --- | --- |
| `m.elliptic_k_at(p)` | 1 / √d | m < 1 | Increasing |
| `m.elliptic_e_at(p)` | √d | m ≤ 1 | Decreasing |

Increasing m decreases d at every positive θ. Integrating the pointwise
inequalities proves both directions, so two endpoint evaluations suffice
for a finite image. At either signed zero both values are π/2. At m = 1
the first integrand becomes sec θ, with divergent integral, while the
second becomes cos θ and integrates to 1.

| Measurement | First kind | Second kind |
| --- | --- | --- |
| [0, 1] | Partial [π/2, +∞) | Defined [1, π/2] |
| [0, 2] | Partial [π/2, +∞) | Partial [1, π/2] |
| [1, 2] | Undefined | Partial [1, 1] |
| [2, 3] | Undefined | Undefined |

The table gives the exact ranges before decimal rounding. Empty
measurements remain empty. As with other `RealSet` operations,
combining the two outputs loses their dependence on the common m.

## Complete third kind

Use `n.elliptic_pi_at(&m, p)` for Π(n|m), the integral of
1 / ((1 − n sin²θ) √d). The characteristic n and parameter m
vary independently over their Cartesian product, even if the same
measurement supplies both. The ordinary real integral requires n < 1
and m < 1. If either input is empty the result is empty. If either
input has no values below one, the result is undefined.

The positive integrand increases in each coordinate. Its minimum
therefore uses both lower endpoints. If both measurements lie strictly
below one, the maximum uses both upper endpoints. Otherwise, fix the
other coordinate at any valid point. As m approaches one the integrand
tends to a positive multiple of sec θ near π/2, and as n approaches
one it tends to a positive multiple of sec²θ there. Both limits have
divergent integrals. Monotone convergence gives a partial upper ray,
even if rounding obscures the other coordinate's distance from one.

For n = 0 the integral reduces to K(m). Reversing the arguments
changes the answer. For example, Π(3/4|0) = π whereas Π(0|3/4) =
K(3/4). The [scalar duplication method](../math/elliptic-integrals.md#complete-third-kind)
uses positive interval operations and a bound on the remaining
integrand. The output, projection and scalar work limits below apply.

## Deciding contact with one

Retain exact interval endpoints and zero-radius balls. For a positive
radius use exact ball membership at one to distinguish a true contact
from an upper endpoint that merely rounds up to one. Because one is
representable, a lower endpoint rounds down to a number below one
exactly when it is below one. Likewise an upper endpoint rounds up
to a number above one exactly when it is above one.

Start with p + 16 digits, doubling up to 8,192 when rounding near
one may leave fewer than eight guard digits in the complement 1 − m.
Restart each attempt from the original ball. If projection still
introduces a false pole at the cap, K and Π return `RealError::Unresolved`
when a finite upper bound is required.
For E, the value 1 remains a valid lower bound in this case.

## Directed evaluation

The [scalar methods](../math/elliptic-integrals.md) form 1 − m
before rounding the parameter and bound the arithmetic-geometric mean.
For E they also enclose the remaining correction sum or use a one-sided
bound near one or at large negative m. Use floor rounding at the
minimizing argument and ceiling at the maximizing argument. Scalar
evaluation supports 1 to 512 output digits, up to 2,048 working digits
and at most 96 iterations per attempt. Unsupported work or a scalar
refusal yields `RealError::Limit`. Arithmetic errors propagate.

The [tests](../../crates/numkit/tests/real/elliptic.rs) compare intervals and balls with
[Acb samples](../../crates/numkit/tests/real/elliptic_ranges.txt) at nine points per window and
check [mpmath point values](../../crates/numkit/tests/elliptic_integrals.txt).
For Π the tests use [Acb brackets](../../crates/numkit/tests/elliptic_third.txt)
at 19 points and 93 rectangles with all four combinations of interval
and ball inputs. Each rectangle uses opposite corners and checks every
reference point strictly inside the rectangle.
They also check Legendre's relation using interval arithmetic at 512
output digits, a complement of 10⁻⁵⁰⁰⁰ and a false pole beyond the
projection cap. Regenerate the [samples](../../tools/elliptic_ranges.py)
from the repository root with python-flint 0.9 installed.

```sh
python3 tools/elliptic_ranges.py | diff -u crates/numkit/tests/real/elliptic_ranges.txt -
python3 tools/elliptic_third.py | diff -u crates/numkit/tests/elliptic_third.txt -
cargo test --locked --features alloc --test real elliptic::
```
