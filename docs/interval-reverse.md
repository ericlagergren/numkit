# Reverse multiplication on extended intervals

Given a known factor B and a product C, recover the possible values x
of the other factor. The constraint holds if **some** b in B satisfies
b·x ∈ C. The [operations](../crates/numkit/src/extended/quotient.rs) use
the argument order and decoration rules of
[IEEE 1788-2015](https://doi.org/10.1109/IEEESTD.2015.7140721) for
`mulRevToPair` and `mulRev`. They support all 21 bounded endpoint
formats and, with `alloc`, `Decimal`. Finite bounds must fit the format. This subset makes no
general conformance claim.

| Call | Result for valid inputs |
| --- | --- |
| `b.try_mul_rev_to_pair(c)` | Two outward closed intervals in increasing order. If there is only one component the second is empty. |
| `b.try_mul_rev(c)` | A single interval enclosing the complete solution set, including any gap. |
| `b.try_mul_rev_in(c, domain)` | A single interval after restricting x to the given domain. |

An ill-formed input makes every output ill-formed. Otherwise an empty
input gives empty outputs. Both single-output operations return
`Trv` for all valid inputs. When B excludes zero, the first output of
the pair operation is ordinary C/B with its division decoration. Every
other valid output of the pair has decoration `Trv`.

## Zero and the two rays

If B and C both contain zero, choosing b = 0 satisfies the constraint
for every real x, even if B contains nothing else. If B is only zero
and C excludes zero, no x works. Signed zeros have identical membership.

In all other cases consider the products divided by the nonzero members
of B. Each sign of divisor gives one connected range. When B spans
both signs and C excludes zero there are two rays. For B = [−2, 1]
and C = [6, 8], the pair is (−∞, −3] and [6, +∞). Its hull is the
whole line. Restricting the domain to [−2, 5] leaves no solutions.

The pair retains both rays even when the rounded inner endpoints meet.
For instance, with B the whole line and C = [1, 1], every nonzero
x works. Each ray has zero as a limit, so the two closed enclosures
touch at zero. Restricting x to [0, 0] still returns the empty set.
For ordinary division, `try_div_split` excludes zero divisors and merges
overlapping rounded components.

## Clipping before rounding

Each branch retains an unrounded quotient n/d, an attained endpoint,
an open zero limit or a missing bound on each side. To compare n/d
with a domain endpoint x, compare n with x·d and reverse the order if
d is negative. Endpoint coefficients have at most 256 bits, so the
product fits the existing 512-bit intermediate. The signed comparison
uses the same alignment as fused products without narrowing the product.
Only after clipping each branch and taking the hull does the algorithm
round the surviving endpoints. An irrelevant edge cannot cause overflow.

For example, 3x = 1 on a grid of tenths gives the enclosure [0.3, 0.4].
Neither [0.3, 0.3] nor [0.4, 0.4] contains an exact solution. The clipped
operation rejects both. These distinctions matter in constraint solvers.

## Decimal endpoints

Pass a mutable context after the operands. The pair, hull and restricted
hull use the same domain, ordering and decoration rules as bounded
endpoints.

| Bounded | Decimal |
| --- | --- |
| `b.try_mul_rev_to_pair(c)` | `b.mul_rev_to_pair_with(&c, &mut cx)` |
| `b.try_mul_rev(c)` | `b.mul_rev_with(&c, &mut cx)` |
| `b.try_mul_rev_in(c, domain)` | `b.mul_rev_in_with(&c, &domain, &mut cx)` |

For clipping, compare the numerator to the exact, unrounded product
from the decimal fused multiply-add implementation. This step can use
as many digits as the sum of the two operand lengths. It leaves the
caller's status flags unchanged even if the product lies outside the
context's exponent range.

Round only the surviving bounds outward. A coarse precision can widen
a result beyond the supplied domain. For example, if B and C both
contain zero, the exact answer for the domain {1.5} is {1.5}. At one
digit the result is [1, 2]. Finite overflow is an error. An exact context
rejects nonterminating quotients. An unrepresentable inner boundary
can prevent a pair without preventing the hull.

## Checks

The [tests](../crates/numkit/tests/reverse_product.rs) use forward products
on a grid of sixths. Integer endpoints from −3 to 3 give finite quotient
boundaries with denominators 1, 2 or 3. Testing at ±4 detects unbounded
rays. The 43 intervals and rays, including the whole line, yield 1,849
factor and product pairs and 79,507 triples with a candidate domain.
The same grid checks decimal enclosures at three significant digits.
A difference at place 800 and a product outside the global decimal
exponent range exercise exact clipping.
Other cases cover all endpoint formats, signed zero, underflow, overflow,
empty and ill-formed data and a 150-place cancellation in `Fixed256`.
The [ITF1788 test vectors](https://github.com/JuliaIntervals/ITF1788.jl/blob/ecb6f58fdf0a3106931691f67463f6f75ebdad6a/src/itl/libieeep1788_mul_rev.itl)
illustrate the pair ordering and decoration cases for binary endpoints.
