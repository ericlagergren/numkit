# Correct rounding of powers of two and ten

With `alloc`, [`Context::exp2_certified` and `Context::exp10_certified`](../../crates/numkit/src/math/certified_exp/powers.rs)
round in the destination mode. Their `_with_limit` forms allow at most
the requested number of working decimal places, capped at 100,000.
NaNs, infinities and zeros bypass the work check. All other inputs,
including integers, require a finite-precision context whose precision
p fits the budget. Failure to certify a result returns a quiet NaN and
adds only `INSUFFICIENT_STORAGE` to the caller's flags.

## Exact values and range

For either base b, zero gives one, positive infinity gives infinity and
negative infinity gives positive zero. Exact finite outputs pass through
the context's exponent clamp. A signaling NaN quiets and raises
`INVALID_OPERATION`.

For b = 10 set k = 1. For b = 2 set k = 4, since 2⁴ > 10.
At x ≥ k(Emax + 1) the result overflows. At x ≤ k(Etiny − 1)
it is at most one tenth of the least positive result. In either case
the context can determine the value and flags for every rounding mode
without constructing the power. Inputs between these cutoffs have at
most 19 digits before the decimal point.

For 0 < |x| < 10^(-p-2), the derivative b^x ln(b) is less than 6 on
the segment joining zero and x. Thus |b^x − 1| < 6 × 10^(-p-2).
Round 1 ± 10^(-p-1), choosing the sign of x. The proxy lies on the
same side of one and strictly inside the same half gap. It agrees on
tininess even if one is the least positive normal.

For an integer exponent n, 10^n is a single coefficient digit with
exponent n. For 2^n the coefficient is 2^n at exponent zero for n ≥ 0,
or 5^|n| at exponent n for n < 0. Construct the coefficient exactly
through n = 4(p+1) or |n| = 2(p+1), respectively. Both 2⁴ and 5² lie
strictly between 10 and 100, so these coefficients fit 2(p+1) digits.
Beyond the cutoffs they have at least p+2 digits. Their last digit is
nonzero. Dropping two or more digits therefore produces neither an exact
result nor a tie, including when the exponent range forces extra cuts.

For any noninteger decimal exponent m/n in lowest terms, n > 1. If
b^(m/n) were rational, its nth power would have an exponent of 2 in
its prime factorization divisible by n. That exponent equals m for
both bases, a contradiction. The result is irrational.

## Refinement

At w working places, [integer logarithm bounds](certified-log.md)
enclose ln(b) in units of 10^−w. Retain the first w+1 significant digits
of |x| and a flag indicating any nonzero omitted tail. If the retained
integer is H and the original stored exponent plus the number of discarded
digits is e, then H × 10^e is a lower bound. Add one to H for the upper bound if the
flag is set.

Multiply the two lower bounds and the two upper bounds exactly.
For negative x, negate the products and reverse their order. Apply
the [monotone exponential enclosure](certified-exp.md) to each endpoint,
taking the lower bound on the left and the upper bound on the right.
The input prefix and separate exponent keep work independent of the
distance between the input and output exponents. Storage also depends on
the input and arithmetic scratch. Exact products can have twice the
working width plus carry digits.

Round both endpoints in fresh copies of the destination with flags
cleared. Accept identical representations only if *all* final flags
agree, including `INEXACT`, and neither endpoint signals failure. The
exact and tie cases were separated above. The same monotonicity and
tininess argument as for the natural exponential now applies. Otherwise
double w up to the budget and retry from the original input. A failed
attempt cannot leak intermediate conditions to the caller.

## Independent checks

The [generator](../../tools/certified_powers.py) brackets fractional
powers with directed MPFR `exp2` and `exp10`. Libmpdec rounds both
bounds for all ten modes and must agree on the value and conditions.
The [tests](../../crates/numkit/tests/certified_powers.rs) also check
eighth roots against integer floor roots, powers around the exact
construction cutoffs, wide arguments, tiny corrections, traps and
refinement exhaustion.
