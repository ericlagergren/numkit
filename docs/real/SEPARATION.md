# Proving zero for expressions with real roots

The [adaptive evaluator](../../crates/numkit/src/real/adaptive.rs) can prove
that `sqrt(5 + 2 sqrt(6)) − (sqrt(2) + sqrt(3))` is zero even when
independent interval evaluations keep straddling zero. It uses a lower
bound for the magnitude of any nonzero result. The same test applies to
the temporary difference used by `compare`.

The [proof](../../crates/numkit/src/real/separation.rs) covers integer,
`Rational`, `QuadraticSurd` and exact finite endpoint leaves in the
evaluation radix.
Supported operations include negation, addition, subtraction, multiplication,
division and real roots of positive integer degree. It runs only on
already evaluated expressions. Each even root in the expression
therefore has a nonnegative argument and each divisor excludes zero.
A child evaluation error or exhausted work budget takes precedence.

The [root tests](../../crates/numkit/tests/real/nth_root.rs) exercise
`nth_root(n)` in both radices. Degree zero gives a domain error, degree
one returns the input and degree two uses `sqrt`. Odd degrees allow
negative arguments. For larger degrees, signed zeros and exact radix
powers with exponent divisible by n need no scaled radicand. Other
endpoints use directed rounding in the native root kernel and remain
subject to its work and storage limits.

## A bound for every conjugate

Represent a value conceptually as a/b for algebraic integers a and b,
with b nonzero. Store only two integer exponents A and B such that
every conjugate of a has magnitude at most 2ᴬ and every conjugate of b
has magnitude at most 2ᴮ. A rational leaf uses the component bit lengths,
with B = 0 for a unit denominator. Negating the numerator preserves its
bound.

For an exact binary or decimal input x = c Rᵉ, let h = min(e, 0).
Its denominator R^(−h) has exponent bound B = −h in binary and B = −4h
in decimal. For a nonzero input the integer numerator c R^(e−h) has
d = adjusted(x) + 1 − h radix digits. Take A = d in binary and A = 4d
in decimal, using 10 < 2⁴. Either signed zero uses A = B = 0. This
calculation never expands a large positive or negative power.

For a second input c/d with bounds C and D, use these rules.

| Value | Numerator exponent | Denominator exponent |
| --- | --- | --- |
| a/b ± c/d | 1 + max(A+D, B+C) | B+D |
| (a/b)(c/d) | A+C | B+D |
| (a/b)/(c/d) | A+D | B+C |
| ⁿ√(a/b) | ⌈(A+(n−1)B)/n⌉ | B |

For addition and subtraction use the triangle inequality on ad ± bc.
Products and quotients use the products of the indicated components.
For an nth root take the numerator to be b·ⁿ√(a/b), whose nth power
is a·b^(n−1). This choice works even when b is negative. The numerator
is integral over the algebraic integers, hence an algebraic integer.
Each conjugate has magnitude bounded by the nth root of the bound
for a·b^(n−1). Only the exponents are needed.

A `QuadraticSurd` stores a ± √q with rational a and q. The stored q
already includes the squared coefficient of the radical. Use the same
bounds as for one square root followed by addition or subtraction.
When q = 0 only the rational part remains and the field degree is
unchanged. The ordinary enclosure still comes from the surd kernel.

Adjoining a root of degree n to the field generated so far increases
the field degree by at most a factor of n. Multiplying the degrees of
all distinct root nodes, including a factor of two for each surd leaf
with nonzero q, gives an upper bound N for the field degree. If a is
nonzero, its field norm is a nonzero integer, with magnitude at least
one. All factors except the chosen embedding have product of magnitude
at most 2^((N−1)A). Dividing the resulting lower bound on |a| by the
upper bound on |b| gives

    |a/b| ≥ 2^(−E),     E = (N−1)A + B.

## Strict endpoint test

First require a non-singleton interval containing zero. For each nonzero
endpoint x of radix R, an adjusted exponent strictly less than −k gives
|x| < R⁻ᵏ. Use k = E in binary and k = ⌈E/3⌉ in decimal. In decimal,
10⁻ᵏ ≤ 2⁻³ᵏ ≤ 2⁻ᴱ. The strict test on both sides excludes every nonzero
answer. No power or scaled rational needs to be constructed. Zero
endpoints pass directly.

A proof returns [−0, +0]. This certifies equality for `sign` and
`compare`. Rounding can still require a sign of zero. Unsupported
leaves or operations, overflow in the checked exponent or degree
arithmetic, or failure of either endpoint test leave the ordinary
enclosure in force.

## Intermediate domains

Before evaluating a root, a logarithm, `exp(ln(x))` or a quotient, the
evaluator can use the strict zero test on the argument or denominator.
For instance, two independent square roots in `sqrt(2) * sqrt(2) − 2`
usually give an interval straddling zero. Proving zero permits an outer
square root and makes division by that difference a domain error.
Independent π terms and intervals too wide to prove zero still use
the ordinary domain checks.

The parent must first have obtained all child enclosures and passed
its own work check. A singleton retains its quantum and zero signs.
For a newly proved zero the cached argument becomes [−0, +0], so later
users, including the shared-square shortcut, see both possible signs.
An angle on a branch cut can remain unresolved. Division by a proved
zero fails directly.

The intermediate tests share one lazy map per precision pass. The first
query can count all distinct roots. Further queries can encounter
previously visited subgraphs, so each entry also stores a local degree
bound. For two operands the compositum has degree at most the product
of their degrees. When both are the same node, use its bound only
once. Other overlapping paths may count a root repeatedly, weakening
the bound. Overflow skips the optional proof. Fresh final tests still
count each distinct root once even if the local bound overflowed.

## Correlated zero signs

Let x be one shared expression. Proving x = 0 can leave both signs
possible, for example after subtracting two independent enclosures of
√2. Either choice gives +0 for `&x * &x`. In `&x * -&x` or `-&x * &x`
the signs are opposite, so the product is −0. The evaluator checks
node identity and at most one explicit negation. Matching enclosures
of unrelated expressions cannot establish this correlation.

Both operands must have succeeded, the product must pass its work
check, and both bounds must contain zero. A zero singleton in either
operand suffices. Otherwise the intermediate test above must prove
zero. When both operands already enclose just zero, ordinary directed
multiplication supplies the product quanta. Only the product acquires
the proved sign. A separate use of x at the `atan2` branch cut can
still be unresolved, and a zero divisor still gives a domain error.

## Nonzero rounding boundaries

When the two finite endpoints round differently in `round_with`, an
exact value may lie on a grid point or halfway between points. The
[boundary test](../../crates/numkit/src/real/separation/rounding.rs)
tries the two rounded endpoints and their exact midpoint as candidates.
The rounded values need not be adjacent. For `ZeroFiveUp` the two
neighbors may skip an exact grid point and can have unequal distances
to it at a radix transition. In that mode, round the lower bound up
and the upper bound down to find candidates instead. The actual result
always uses the requested mode. The test skips zero-containing
enclosures, zero candidates and candidates outside the source interval.

For a candidate t the rational field extension has degree one. Thus the
same field degree bound N applies to x − t. Use the subtraction rule with
the bounds for the full expression and the finite endpoint t. Since x
and t are both in the source interval, |x − t| is at most its width.
Compute a one-digit upper bound on the width with rounding toward positive
infinity. If that bound passes the same strict exponent test as above,
x = t. Run the ordinary target rounding operation on the singleton [t,t]
and return this singleton as the certificate.

Before subtraction the nonzero endpoints must have adjusted exponents
at most one apart. The same guard applies before adding two nonzero
rounded candidates. When one term is zero, discard it and its quantum.
The midpoint uses a private context with the larger of the original
endpoint precisions. Ignore the midpoint if its calculation is inexact
or overflows. All speculative status flags stay local. Failed attempts
leave the ordinary result and budget in force. This additional test
applies only to rounding in the endpoint radix.

## Work and storage

The first successful final interval containing zero with positive width
triggers at most one traversal for the zero test. The boundary test
can make one additional traversal on rounding disagreement, reusing
its metadata for every candidate and later pass. A map keyed
by node identity accounts for shared subexpressions. With v visited
nodes, there are at most 2v child edges, O(v log(v+1)) map operations
counted in comparisons, and O(v) temporary records. Component bit lengths
use borrowed limbs. The map and stack hold integer bounds and references.
They are discarded after computing the bounds. Later precision passes
reuse the result or the recorded absence of a bound.

The intermediate map stores one record per visited node, including
failed estimates. It is discarded at the end of the pass. Because
queries share that map, the same time and space bounds apply to all
intermediate checks together in one pass.

The ordinary evaluator still charges each node evaluation and counts
retained enclosures as scratch. The proof evaluates no extra nodes,
retains no extra enclosures and adds no series terms. It runs only on
an already evaluated graph. As the number of unrelated roots increases,
the required precision can grow exponentially.

[Separation](../../crates/numkit/tests/real/separation.rs) and
[domain tests](../../crates/numkit/tests/real/domains.rs) exercise both radices,
nearby unequal expressions, signed zeros, invalid inputs and shared nodes.

```sh
cargo test --locked --features alloc --test real -- separation:: nth_root:: domains::
cargo test --locked --features alloc --lib real::separation
```
