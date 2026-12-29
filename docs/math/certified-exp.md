# Correct rounding of the natural exponential

With `alloc`, [`Context::exp_certified`](../../crates/numkit/src/math/certified_exp.rs)
uses the caller's rounding mode. The existing `Context::exp` keeps its
guarded half-even contract. `exp_certified_with_limit(x, w)` limits the
working decimal places to `w`. The default is 100,000. Both methods
report a quiet NaN and `INSUFFICIENT_STORAGE` if the result cannot be
certified in that budget.

[Certified powers of two and ten](certified-powers.md) combine these
exponential bounds with directed logarithms and exact integer powers.

The [real exponential integrals](exp-integrals.md) use directed
exponential evaluations to enclose E₀ and the recurrence for Eₙ.
[`Context::exp_m1_certified`](certified-expm1.md) uses the same bounds
and checks the final subtraction of one in the requested rounding mode.

## Special and extreme inputs

- Both signs of zero give one. Positive infinity gives infinity, and
  negative infinity gives positive zero. Exact finite answers respect
  the context's exponent clamp. NaNs propagate, with signaling NaNs
  quieted and `INVALID_OPERATION` raised.
- A finite nonzero decimal is algebraic. By the Hermite–Lindemann theorem
  its exponential is transcendental. A decimal result must therefore be
  inexact. An exact context reports exhaustion for these inputs.
- If the input magnitude is at least 10¹⁹, use exp(3) > 10. The result
  either exceeds 10^(3 × 10¹⁸) or falls below its reciprocal.
  These bounds are beyond the largest supported adjusted exponent and
  well below half the least subnormal. The standard overflow and tiny
  result paths select the destination value and conditions.
- For nonzero |x| < 10^(-p-2), where p is the requested precision,
  |exp(x) − 1| < 2|x| by the mean value theorem. The two neighbors of
  one are each at least 10^(-p) away. Round 1 ± 10^(-p-1) with the sign
  chosen by x. The proxy and exp(x) lie on the same side of one, inside
  the same half gap, and have the same tininess classification.

## Enclosing a finite result

Let B = 10^w for one evaluation at w decimal places. If |x| has d digits
before the decimal point (zero when |x| < 1), choose k ≥ 4(d + 1).
Then t = |x| / 2^k < 1/16. Extra halvings shorten the series. All
constants here are exact integers.

1. Enclose Bt by its integer floor and ceiling. Discarding a fractional
   part of B|x| before division by 2^k preserves the floor. Any discarded
   nonzero digit or division remainder requires an increment for the
   ceiling.
2. Starting with the term B, form the next term with integer products.
   Multiply each endpoint by the corresponding bound for Bt and divide
   by B and the term index n. Round the lower result down and the upper
   result up. Positivity makes the recurrence monotone. Adding these
   integer bounds therefore encloses B times each partial sum.
3. When the first omitted term's upper bound is at most one unit,
   every subsequent ratio is at most 1/16. The remaining scaled sum is
   between zero and 16/15. Adding two units to the upper partial sum
   encloses the entire tail. The loop has a separate w + 2 iteration
   limit. Failure to reach the stopping condition gives no enclosure.
4. For negative x, take reciprocals in reversed order. For the scaled
   interval [L, U], divide B² by U downwards and by L upwards.
5. Square both positive endpoints k times. Each coefficient square is
   exact before discarding digits beyond w significant digits. Increment
   only the upper coefficient when a discarded digit is nonzero. Double
   the exponent and account for the shift. This preserves inclusion
   through every squaring. Checked exponent arithmetic fails the attempt
   if the workspace cannot represent a bound.

The [certified hyperbolic sine and cosine](certified-hyperbolic.md)
use these bounds on exp(|x|), enclosing the reciprocal and halving
both terms before the final addition or subtraction.

## Decision and conditions

Round both endpoints in copies of the destination context with cleared
flags. All ten modes are monotone for positive arguments, including
`ZeroFiveUp`, which selects the same neighbor throughout each open gap.
Require identical results including exponent and sign. Require identical
conditions including `INEXACT`. Exactness follows separately from the
transcendence argument. The pre-rounding tininess boundary is a single
threshold, as is overflow for each mode. Agreement on both classifications
therefore covers the enclosed value. Underflow follows from tininess and
inexactness. An inexact zero has the minimum exponent and is clamped.
A nonzero finite inexact answer already fits the upper exponent limit
after the precision cut.

Only a successful decision raises the resulting flags in the caller.
Otherwise double w, capped by the budget, and recompute from the input.
Precision bounds the working digits. Total bytes also depend on storage and arithmetic scratch. The algorithm uses a
fixed number of coefficient buffers and exact products with up to twice
the working digits plus carry space.

## Implementation boundary

The mathematical argument above assumes exact coefficient arithmetic,
correct decimal rounding, flag propagation and checked exponent arithmetic.
Independent review and a mechanical refinement proof of the whole Rust
call remain open. In the [implementation](../../crates/numkit/src/math/certified_exp.rs)
`reduce` encloses the input, `term` and `series` enclose the partial sum and
tail, `signed_bounds` reverses reciprocal endpoints and calls `square`,
and `refine_exp` compares both projected results and their full flags.
The ordinary `Context::exp` can use a word kernel, the small-argument
bound or the last approximation in `refined`. It has no equivalent
end-to-end guarantee.

## Independent checks

[The generator](../../tools/certified_exp.py) uses the repository's
directed MPFR harness. It encloses the input, evaluates the monotone
exponential outwards and converts the bounds to decimal outwards.
The 106 input and clamp combinations give 1,060 decisions over ten modes.
Python's libmpdec must agree on both the value and status for both
endpoints. Cases straddle ties, powers of ten, subnormal transitions,
rounding to zero and overflow. [The tests](../../crates/numkit/tests/certified_exp.rs)
also exercise repeated traps and exhaustion on an unresolved midpoint.

Run from the repository root with GNU/Linux libmpfr.so.6 installed.

```sh
python3 tools/certified_exp.py > crates/numkit/tests/certified_exp.txt
cargo test --locked --features alloc --test certified_exp
```

## Shifted functions on decimal intervals and balls

With `alloc`, [`exp_m1_with` and `ln_1p_with`](../../crates/numkit/src/interval/functions/shifted.rs)
enclose exp(x) − 1 and ln(1 + x). Both increase, so evaluate the lower
endpoint downward and the upper endpoint upward. For the logarithm,
reject a finite interval reaching −1 before arithmetic. Balls use the outward
input interval and cover both result endpoints after recentering. A ball
can fail the domain test when rounding alone introduces −1.

On `ExtendedInterval<Decimal>`, `exp_m1_with` maps a missing lower bound
to −1 and leaves a missing upper bound unbounded. A finite image of
an unbounded input retains at most `Dac`. For `ln_1p_with` intersect
the original domain with (−1, +∞) before computing endpoints. An input
ending at or below −1 gives the empty set. Approaching −1 from above
with invalid values present gives an unbounded lower end and `Trv`.
The [decorated tests](../../crates/numkit/tests/extended_decimal_shifted.rs)
exercise MPFR images, both rays, clamped limits and saturation. Neither
operation strengthens a decoration. Both preserve empty inputs and NaI.

Both functions preserve signed zero. For nonzero inputs at precision p,
the following two shortcuts avoid subtracting nearly equal quantities or
computing an exponential too small for the working range.

- If adjusted(x) < −p − 1, bound exp(x) − 1 between x and x + x² and
  ln(1 + x) between x − x² and x. Both remainders have the indicated
  signs by convexity or concavity. Here |x| < 1/2. The derivative of
  exp(x) − 1 − x has magnitude at most 2|x| by the mean value theorem,
  and the derivative of x − ln(1 + x) has magnitude |x/(1 + x)| ≤ 2|x|.
  Integrating gives the stated bounds. One directed fused operation
  preserves the correction even when x² alone would underflow.
- If x ≤ −3(p + 1), then 0 < exp(x) < 10⁻⁽ᵖ⁺¹⁾ since exp(3) > 10.
  Both exp(x) − 1 and 10⁻⁽ᵖ⁺¹⁾ − 1 lie strictly inside the gap of
  width 10⁻ᵖ immediately above −1. A narrower exponent range may widen
  that gap. Rounding the second expression in either direction therefore
  produces the corresponding bound for the first.

Otherwise use p + 24 + max(0, −adjusted(x)) working digits and the full
exponent range. Subtract one from the directed exponential before
applying the caller's limits. For x < 10 add one to the original operand
before the [certified logarithm](certified-log.md), retaining cancellation
near −1. For x ≥ 10 use ln(x) + ln(1 + 1/x) so adding one cannot overflow.
Compute both terms from the exact x, directing even the reciprocal outward.

These are enclosures. Guard digits improve accuracy without promising
the narrowest representable interval. Nontrivial exact requests and
exhaustion of the 100,000-place budget give `Range` with
`INSUFFICIENT_STORAGE`. Working or final overflow gives `Range` with
`OVERFLOW`. Endpoint conditions accumulate without changing the caller's
rounding mode or traps. The [tests](../../crates/numkit/tests/interval_decimal_shifted.rs)
reuse directed MPFR vectors and exercise signed zero, tiny corrections,
extreme arguments, midpoint ties and narrow exponent limits.

## Intervals and balls

`Interval<Decimal>::exp_with` uses monotonicity on the whole real line.
It rounds exp(lo) toward negative infinity and exp(hi) toward positive
infinity. Underflow can produce a lower bound of positive zero. Overflow,
including saturation to a finite endpoint, or exhaustion of the working
budget returns `ConversionError::Range`.

`Ball<Decimal>::exp_with` first encloses the input ball by rounding its
endpoints outward. It then encloses the exponential interval with a new
ball. Its radius covers both distances from the rounded midpoint, so
even a singleton input may give a nonzero radius. A symmetric ball can
extend below zero near underflow.

Each endpoint evaluation records fresh conditions and merges them into
the supplied context. Existing flags do not cause a new operation to fail.
The caller's rounding mode and trap mask are preserved.

## Hyperbolic sine and cosine on finite intervals

The [decimal interval methods](../../crates/numkit/src/interval/hyperbolic.rs)
use the fact that sinh is increasing and odd. For cosh use the smallest
and largest magnitudes in the interval, including zero when present.

For a positive argument a, let u = exp(a). Both u − 1/u and u + 1/u
increase on u ≥ 1. Round u in the requested direction, divide −1 or
+1 by that bound, add u and divide by two, all in the same direction.
For a negative argument to sinh, reverse the direction before negating.
The exponential, reciprocal and sum use the full exponent range. Only
the final division uses the caller's limits. For example, exp(7) exceeds
999.999 but both sinh(7) and cosh(7) fit in six digits with a maximum
adjusted exponent of two.

Near zero a subtraction can lose leading digits. At precision p we use
p + 24 + max(0, −adjusted(a)) working digits for the exponential formula.
For adjusted(a) < −p − 1 use the simpler bounds

- a ≤ sinh(a) ≤ a + a²
- 1 ≤ cosh(a) ≤ 1 + a².

Indeed, for 0 < a < 1, every remaining series term is bounded by a²
times its reciprocal factorial, and the sum of 1/k! for k ≥ 2 is
e − 2 < 1. Round the leading term down and use an upward fused multiply-add
for the upper bound. This keeps a positive upper correction even when
exp(a) would round to one at the target precision.

These are enclosures. They can be wider than the tightest representable
interval. Zero is exact, including the sign of sinh. An exact context
rejects nonzero inputs. If the exponential formula exceeds the 100,000-place
certification budget, the operation returns `Range` with
`INSUFFICIENT_STORAGE`. Working or final overflow returns `Range` with
`OVERFLOW`. Intermediate and final flags accumulate in the caller.

The [tests](../../crates/numkit/tests/interval_decimal_hyperbolic.rs)
use [directed MPFR references](../../crates/numkit/tests/interval_inverse.txt)
and check zero, tiny arguments, underflow, overflow and exhaustion.

## Hyperbolic functions on decorated intervals

The [decorated methods](../../crates/numkit/src/interval/hyperbolic/extended.rs)
reuse the finite decimal bounds. Both `sinh_with` and `tanh_with` increase
on the entire real line. An unbounded end stays unbounded for sinh.
For tanh use the closed limit −1 or 1, rounded in the caller’s context
so clamping applies. A bounded result from a ray still has decoration
at most `Dac`.

For `cosh_with`, select the point nearest zero for the minimum. An input
containing zero has minimum one. Either unbounded side makes the result
unbounded above. Otherwise round up the value at the endpoint of greater
magnitude. Only required extrema can cause an arithmetic error. For
example, [−10, +∞) maps to [1, +∞) even when cosh(−10) would overflow.

All three methods preserve the input decoration, empty intervals and NaI.
The [tests](../../crates/numkit/tests/extended_decimal_hyperbolic.rs)
cover rays, crossing zero, finite saturation, tiny arguments, signed
zero, clamped limits and discarded endpoints.

## Hyperbolic tangent on finite intervals

[`Interval<Decimal>::tanh_with`](../../crates/numkit/src/interval/hyperbolic.rs)
uses monotonicity and odd symmetry, including for signed zeros. For a
positive argument a, set t = exp(−a)². Then tanh(a) = (1 − t)/(1 + t).
The numerator is nonnegative and the denominator is positive. For a
lower bound round the exponential, square and denominator up, then
round the numerator and final quotient down. Reverse all directions
for the upper bound. This avoids a growing exponential.

- For adjusted(a) < −p − 1, use a − a² ≤ tanh(a) ≤ a. The derivative of
  a − tanh(a) is tanh(a)², bounded by a², so the difference is at most
  a³/3. A downward fused multiply-add preserves the lower correction.
- For a ≥ 2(p + 2), use 0 < 1 − tanh(a) < 2 exp(−2a) < 10^(−p−1),
  since exp(3) > 10. Both tanh(a) and 1 − 10^(−p−1) lie strictly
  between 1 − 10^(−p) and 1. No p-digit decimal lies in that gap.
  Subtracting 10^(−p−1) from one in the caller's context therefore
  gives the same directed result, even with a narrower exponent range.

Neither shortcut needs an exponential evaluation. Other nonzero inputs
use the same working precision and certification budget as `sinh_with`.
An exact context accepts only zero arguments.

## Hyperbolic functions on decimal balls

The [ball methods](../../crates/numkit/src/interval/hyperbolic.rs)
`sinh_with`, `cosh_with` and `tanh_with` first round the input endpoints
outward in the caller's context. The resulting interval must fit, even
when the function is bounded. After evaluating the interval image,
round its midpoint to nearest even and cover both distances with an
upward-rounded radius.

For example, at four digits tanh(1) lies in [0.7615, 0.7616]. Its
midpoint rounds to 0.7616. A radius of 0.0001 is necessary to cover
the lower endpoint. This widening can carry a ball past ±1 near the
limits of the hyperbolic tangent.
