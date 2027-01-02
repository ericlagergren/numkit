# Integer-order Hankel functions

With `special`, [`Context::hankel_1` and `Context::hankel_2`](../../crates/numkit/src/math/hankel.rs)
take a signed `i32` order n and a real decimal operand x. Each returns
`Complex<Decimal>`. On the positive real axis the definitions are

```text
Hₙ⁽¹⁾(x) = Jₙ(x) + i Yₙ(x)
Hₙ⁽²⁾(x) = Jₙ(x) − i Yₙ(x).
```

## Rounding and status

The caller's rounding rule applies independently to both signed
components. For Hₙ⁽²⁾, evaluate Yₙ with the direction reflected through
zero and negate the rounded value. This swaps `Ceiling` with `Floor` and
`HalfCeiling` with `HalfFloor`. All other modes commute with negation.

At n = 0 and x = 1, Y₀(1) is approximately 0.08825696422. At three
significant digits with `Ceiling`, the imaginary component of H₀⁽¹⁾
is 0.0883 and that of H₀⁽²⁾ is −0.0882. Conjugating the rounded first
value would give −0.0883 instead.

The context accumulates both component statuses while retaining its
rounding rule and trap mask. Underflow and overflow apply independently.
If either evaluation returns a NaN, both components receive that NaN.

## Domain and limits

Positive finite inputs require x ≥ 10⁻¹⁰⁰⁰, adjusted exponent at most
1,572,864, |n| ≤ 64 and 1 through 256 significant digits. The
[Y recurrence](bessel-second.md) allows 2,016 series steps per attempt
with up to 640 working digits and eight additional places for constants.
The [J series](bessel.md) determines its index bound from the argument
and working precision. Above 672 for Y and 928 for J use a
[Hankel expansion](bessel-wave.md), with a convergent-series fallback
for J when the working precision calls for a tighter enclosure.
Exceeded limits, exact contexts and unresolved rounding give quiet
NaNs with `INSUFFICIENT_STORAGE`. No formal proof of correct rounding
is claimed.

The [measured Hankel functions](../real/BESSEL-SECOND.md#cartesian-hankel-enclosures)
retain their separate upper endpoint limit of 64.

Special inputs are handled before the finite work limits.

- Both signs of zero use the limit from positive x. For n ≥ 0 the real
  component is one at n = 0 and positive zero otherwise. The imaginary
  component is −∞ for Hₙ⁽¹⁾ and +∞ for Hₙ⁽²⁾, with `DIVISION_BY_ZERO`.
- At positive infinity and n ≥ 0 the real component is +0. The imaginary
  component is +0 for Hₙ⁽¹⁾ and −0 for Hₙ⁽²⁾.
- Negating the order multiplies both components by (−1)ⁿ, including
  their signs at zero and infinity.
- Negative nonzero arguments signal `INVALID_OPERATION` and give two
  quiet NaNs. NaNs propagate with payload and sign. Signaling NaNs
  raise `INVALID_OPERATION` and become quiet.

## Independent checks

The [generator](../../tools/hankel.py) uses Acb through python-flint 0.9.0.
It computes both functions using the modified Bessel function K at complex
arguments, independently of the real J and Y series. For u = −i in the
first case and u = +i in the second, the identity is

```text
Hₙ(x) = (2/π) u^(n+1) Kₙ(ux).
```

The generator uses 720 digits at x = 672 and 672.01 for cancellation,
2,250 at x = 10⁻¹⁰⁰⁰ and 560 elsewhere. It checks that the enclosures
agree under conjugation and stores
[bounds for both components](../../crates/numkit/tests/hankel.txt) strictly
between neighboring decimal grid points. The grid is finer at x = 64 and 672 for
the 256-digit tests and for the correction just below one at x = 10⁻¹⁰⁰⁰.

The [tests](../../crates/numkit/tests/hankel.rs) round both endpoints of
each component, reversing and negating the imaginary bounds for Hₙ⁽²⁾.
They compare values and flags for 24 cases in ten modes, including
negative orders, both sides of zeros of J₀ and Y₀, x = 64.01 just above
the former limit and x = 672 at order −64. At x = 672.01 the two
components use different series. At 70000 both use the large-argument
expansion.

```sh
python3 -B tools/hankel.py
cargo test --locked -p numkit --features special --test hankel
cargo test --locked -p numkit --features special --lib hankel
```
