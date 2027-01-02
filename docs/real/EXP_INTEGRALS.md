# Real exponential integrals on measurements

`x.ei_at(p)` encloses the real exponential integral Ei(x), the principal
value of the integral of exp(t)/t from −∞ to x. `x.expint_at(n, p)`
encloses Eₙ(x), the integral of exp(−xt)/tⁿ from 1 to infinity.

## Ei on either side of zero

The derivative exp(x)/x is negative to the left of zero and positive
to the right. Evaluate the bounding arguments in reverse order for
negative inputs. If the measurement contains zero, the image of
each nonempty side extends to −∞ because of the logarithm. Use
`Partial(AtMost(upper))` with the greater of the available endpoint
maxima. Either side can determine this bound. On [−1, 0.01] it is
Ei(−1) ≈ −0.21938, and on [−1, 1] it is Ei(1) ≈ 1.89512. A singleton
zero gives `Undefined`.

## Generalized integrals on the nonnegative part

The integrand decreases strictly with x at each t. Evaluate the
upper argument with floor rounding to obtain the lower value and
the lower argument with ceiling rounding to obtain the upper value.
Negative arguments are excluded.

| Order | Behavior at zero | Example on [−1, 0] |
| --- | --- | --- |
| 0 or 1 | +∞ from the right, zero excluded | `Undefined` |
| 2 and above | Finite 1/(n−1), zero included | Bounded partial image at 1/(n−1) |

These limits follow by monotone convergence as x decreases to zero.
The limiting integral of t⁻ⁿ from one to infinity diverges for n ≤ 1.
At those orders an input containing zero and positive values gives
`Partial(AtLeast(lower))`. Higher orders can use the exact rational
limit with both rounding directions. A negative part makes that
image partial even if zero is the only valid argument.

## Limits and verification

Use positive precision. Ei requires a finite upper result.
Exact interval endpoints and singleton balls retain their original
decimal values. Project other balls outward with 16 guard digits.
The projected endpoints must fit the working context. For Eₙ, clip
a discarded negative portion before projection to avoid overflow on that endpoint. Check exact membership
of zero before reporting any pole. A pole introduced only by rounding
gives `RealError::Unresolved`. Empty measurements give `Empty`.

The [scalar kernels](../math/exp-integrals.md) use strict
Taylor and asymptotic bounds for positive Ei, directed exponentials
and interval recurrences for Eₙ, and a continued fraction for
negative Ei and Eₙ beyond magnitude 128. Working precision increases
as needed. Exceeding a work bound or failing to resolve the
directed scalar result gives `RealError::Limit`. Other
arithmetic failures propagate.

The [tests](../../crates/numkit/tests/real/exp_integrals.rs) check [independent Arb bounds](../../crates/numkit/tests/exp_integrals.txt)
near the positive zero of Ei, at large arguments and through
order 64 and exercise the largest `u32` order. They also check negative-side reflection, both possible
maxima at a crossing, exact and near contacts, underflow and discarded
endpoints beyond the exponent range. Run from the repository root
with `cargo test --locked --features real,solve --test real exp_integrals::`.
