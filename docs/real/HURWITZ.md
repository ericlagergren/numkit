# Hurwitz zeta for measured shifts

`a.hurwitz_zeta_at(&s, p)` encloses ζ(s, a) over the positive part of an
interval or ball. The order s is a fixed decimal value. For example,
at s = 2 the shifts [1/2, 1] give the range [π²/6, π²/2].

## Why the endpoints suffice

For s > 1, differentiating the convergent series in a gives
∂ζ(s, a)/∂a = −s ζ(s+1, a). Analytic continuation in s extends this
identity to 0 < s < 1. The factor ζ(s+1, a) is positive by its convergent
series throughout both ranges. At s = 0 the linear formula 1/2 − a has
derivative −1. Thus the function is strictly decreasing in the shift
at every supported order.

At positive orders the identity ζ(s, a) = a⁻ˢ + ζ(s, a+1) gives the
limit +∞ as a decreases to zero. The second term has a finite limit
at every fixed s away from the pole. At order zero the supremum is
instead 1/2. These limits determine how to handle a partial domain.

| Shifts in the original measurement | Result |
| --- | --- |
| None | `Empty` |
| All nonpositive | `Undefined` |
| All positive | `Defined` with lower value at the largest shift |
| Both zero and positive, s > 0 | `Partial(AtLeast(lower))` |
| Both zero and positive, s = 0 | `Partial(Bounded([lower, 1/2]))` |

Compare a ball's center directly with both signs of its radius before
computing endpoints. At positive orders, project the required endpoints
outward at p + 16 digits, retaining exact interval endpoints and exact
singletons. Evaluate at the upper shift with floor rounding and at
the lower shift with ceiling rounding. At order zero translate the
center by the linear formula before adding the signed radius. For
example, a ball centered at 1/2 with radius 10⁻²²⁰ gives exactly
[−10⁻²²⁰, 10⁻²²⁰] even at three digits.

## Work and verification

Nonfinite or negative orders and the pole s = 1 give `RealError::Domain`.
Use 1 through 96 output digits and s ≤ 64. Positive orders and each
shift passed to the series must have adjusted exponents from −1,000 to
1,000. This bound applies to the required evaluation points. An open
end at zero is handled by its limit. Exceeding these budgets or failing
to certify scalar rounding gives `RealError::Limit`. Decimal arithmetic
failures propagate.

The [scalar evaluation](../math/hurwitz-zeta.md) uses directed
Euler–Maclaurin bounds with a strict first-omitted-term remainder or
integral comparison at extreme shifts. It allows up to 256 working
digits and 112 Bernoulli terms per attempt. The original order is
passed unchanged to preserve small distances to the pole.

The [tests](../../crates/numkit/tests/real/hurwitz.rs) use [independent Arb bounds](../../crates/numkit/tests/hurwitz_zeta.txt)
including orders 1 ± 10⁻⁸⁰ and two shifts bracketing a zero for s = 1/2.
They also check the shift recurrence, π² identities, zero contacts,
exponent boundaries and a scalar rounding refusal. Run them from the
repository root with `cargo test --locked --features alloc --test real hurwitz::`.
