# Elementary functions on extended intervals

The [extended methods](../crates/numkit/src/extended/analytic.rs) enclose
the image of every real point where the function is defined. They use
fixed storage. All 21 bounded endpoint formats support cube roots. The
other methods use the directed kernels of the ten BID and DPD formats.

| Method | Real domain | Limits at missing endpoints or poles |
| --- | --- | --- |
| `try_cbrt`, `try_sinh`, `try_asinh` | All reals | −∞ and +∞ |
| `try_exp`, `try_exp2`, `try_exp10` | All reals | 0 and +∞ |
| `try_exp_m1` | All reals | −1 and +∞ |
| `try_ln`, `try_log2`, `try_log10` | (0, +∞) | −∞ and +∞ |
| `try_ln_1p` | (−1, +∞) | −∞ and +∞ |
| `try_cosh` | All reals | +∞ on either side |
| `try_tanh` | All reals | −1 and 1 |
| `try_acosh` | [1, +∞) | +∞ on the right |
| `try_atanh` | (−1, 1) | −∞ and +∞ |
| `try_asin`, `try_acos` | [−1, 1] | Both endpoints are ordinary inputs |
| `try_atan` | All reals | −π/2 and π/2 |

Angles are in radians. The image is closed outward, including finite
limits even when no finite input attains them. For example, applying
`try_exp` to (−∞, 0] yields [0, 1] with decoration `Dac`. A missing
bound represents an unbounded set of real points.

## Domains and decorations

An ill-formed or empty operand passes through unchanged. Evaluation on
a fully valid set preserves the input decoration. Discarding any input
point outside the real domain gives `Trv`, including an empty image.
For example, `try_atanh` on [0, 1] gives [0, +∞) and on [1, 2] gives
the empty set. Both results carry `Trv`. A closed domain endpoint
remains in the input, so `try_acosh` on [0, 1] gives the singleton {0}.

## Bounds and evidence

The functions increase on their domains except for `try_acos`, which
decreases, and `try_cosh`, which increases with absolute value. Thus
the lower bound for `try_cosh` is one whenever the input spans zero.
A ray always has unbounded upper image under `try_cosh`, so no finite
endpoint needs evaluation for that bound.

Finite bounds use the same directed rounding and error handling as
[finite intervals](interval-inverse.md). Directed underflow is allowed.
Overflow at a required finite endpoint, even a finite saturation, or an
unresolved rounding returns `ConversionError::Range`. The enclosures
depend on the [scalar kernel error bounds](../SUPPORT.md), which lack a
formal proof.

The [extended tests](../crates/numkit/tests/extended_elementary.rs)
compare valid finite cases to the corresponding `Interval` methods
and check rays, signed zeros, pole neighbors, partial domains and
extremes. The [finite function tests](../crates/numkit/tests/interval_functions.rs)
and [inverse tests](../crates/numkit/tests/interval_inverse.rs) exercise
the underlying directed bounds against reference values.

## Pointwise extrema

On all 21 bounded endpoint types and `Decimal`, `min` and `max` give the
range of the lesser and greater of two independent values. For example,
the minimum of [2, 5] and [3, +∞) is [2, 5] and their maximum is [3, +∞).
The two functions increase in each argument. Taking the corresponding
extrema of the lower bounds and the upper bounds gives the exact result,
even with unbounded sides. Opposite zero signs give −0 for the minimum
and +0 for the maximum. Other ties retain the first operand's quantum.

An ill-formed operand takes precedence over an empty one. Otherwise an
empty operand gives the empty set. The result retains the weaker decoration
even if its bounds are finite. The [extrema tests](../crates/numkit/tests/interval_extrema.rs)
check every pair of sets on a five-point grid with both unbounded sides.

## Decimal powers of two

With `alloc`, `exp2_with` encloses 2ˣ on finite intervals, extended
intervals and balls with `Decimal` endpoints. The function is increasing.
Missing lower and upper endpoints map to zero and an unbounded end.
Capping the output decoration preserves any weaker input decoration.
Empty and ill-formed inputs keep their state.

At p significant digits, construct an exact coefficient for integral n
with |n| ≤ min(max(4p, 50,000), MAX_PRECISION). This is the same size
limit as [scalar integer powers](../crates/numkit/src/math/mod.rs)
with a one-digit base. For n ≥ 0 form 2ⁿ. For n < 0 form 5⁻ⁿ × 10ⁿ.
Round once, including at zero where the caller may clamp the exponent
of one. In `Context::UNLIMITED` this permits up to 10,000,000 in
magnitude. The next integer and all fractional inputs give `Range`
with `INSUFFICIENT_STORAGE` in that context.

For larger integers at finite precision and for fractional arguments,
use the same [directed logarithm product](../crates/numkit/src/math/certified_exp.rs)
as the base-ten function below, substituting ln(2). A bound on the
argument of exp can widen the output. The 100,000-place working limit
applies on this path. Since 2⁴ > 10, arguments at or above 4(Emax + 1)
overflow and those at or below 4(Etiny − 1) give a value below one tenth
of the minimum positive number. These cutoffs avoid multiplying huge
exponents by ln(2). Overflow of a required finite endpoint returns
`Range`, including when the finite bound saturates. Intermediate rounding
flags stay local, including underflow of a tiny logarithm product.

`Ball<Decimal>` supports both `exp2_with` and `exp10_with`. Round the
input endpoints outward and enclose both output endpoints around the
rounded midpoint. For example, at four digits
the singleton exponent 0.5 gives [1.414, 1.415] for the square root
of two, requiring radius 0.001 around 1.414. The [tests](../crates/numkit/tests/interval_exp2.rs)
compare against MPFR images and use exact rational powers to check the
endpoints, including the switch at ±50,000 for small p.

## Decimal powers of ten

With `alloc`, `Interval<Decimal>` and `ExtendedInterval<Decimal>` support
`exp10_with`. A missing lower endpoint maps to zero. A missing upper
endpoint stays unbounded. At precision four, (−∞, 0.5] maps to
[0, 3.163] with decoration `Dac`.

Representable integral exponents use a decimal shift. For fractional
exponents, each bound uses the [certified logarithm](../crates/numkit/src/math/certified_log.rs)
of ten with up to 20 extra digits. For a lower bound use the lower
logarithm when x is positive, the upper logarithm when x is negative,
then round the product x·ln(10) downward. Reverse both choices for an
upper bound. Monotonicity of the [certified exponential](math/certified-exp.md)
gives an outward bound in the caller's exponent range. The intermediate
rounding can widen the result. Only the final evaluation contributes
status flags on success.

Fractional inputs require finite precision and share the 100,000-place
working limit. Exhausting the budget raises `INSUFFICIENT_STORAGE` and
returns `ConversionError::Range`. Overflow of a required finite bound
also returns `Range`. Directed underflow can give zero on the lower side.
The [decimal tests](../crates/numkit/tests/interval_exp10.rs) raise
bounds for 10^(n/d) to integer powers and compare them with the exact
rational 10^n.
