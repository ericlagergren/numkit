# Proving zero for expressions with square roots

The [adaptive evaluator](../../crates/numkit/src/real/adaptive.rs) can prove
that `sqrt(5 + 2 sqrt(6)) − (sqrt(2) + sqrt(3))` is zero even when
independent interval evaluations keep straddling zero. It uses a lower
bound for the magnitude of any nonzero result. The same test applies to
the temporary difference used by `compare`.

The [proof](../../crates/numkit/src/real/separation.rs) covers integer,
`Rational` and exact finite endpoint leaves in the evaluation radix.
Supported operations include negation, addition, subtraction, multiplication,
division and principal square roots. It runs only on the requested final
result, after ordinary interval evaluation succeeds. Each square root
therefore has a nonnegative argument, and each divisor excludes zero.
A domain error, unresolved intermediate or exhausted work budget
retains its ordinary behavior.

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
| √(a/b) | ⌈(A+B)/2⌉ | B |

For addition and subtraction use the triangle inequality on ad ± bc.
Products and quotients use the products of the indicated components.
For a square root take the numerator to be b√(a/b), whose square is ab.
This choice works even when b is negative. It is integral over the
algebraic integers, hence an algebraic integer. Each conjugate has
magnitude bounded by the square root of the bound for ab.

Adjoining each distinct square root to the field generated so far
increases the degree by at most a factor of two. Counting r square-root
nodes once each gives an upper bound N = 2ʳ for the degree. If a is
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
`compare`. Rounding can still require a sign of zero, and this test
does not establish equality to a nonzero rounding boundary. Unsupported
leaves or operations, overflow in the checked exponent or degree
arithmetic, or failure of either endpoint test leave the ordinary
enclosure in force.

## Work and storage

The first successful interval containing zero with positive width
triggers at most one iterative traversal per evaluation. A map keyed
by node identity accounts for shared subexpressions. With v visited
nodes, there are at most 2v child edges, O(v log(v+1)) map operations
counted in comparisons, and O(v) temporary records. Component bit lengths
use borrowed limbs. The map and stack hold integer bounds and references.
They are discarded after computing the exponent. Later precision passes
reuse that exponent or the recorded absence of a bound.

The ordinary evaluator still charges each node evaluation and counts
retained enclosures as scratch. The proof evaluates no extra nodes,
retains no extra enclosures and adds no series terms. It runs only on
an already evaluated graph. As the number of unrelated roots increases,
the required precision can grow exponentially.

[Tests](../../crates/numkit/tests/real/separation.rs) exercise both radices,
nearby unequal expressions, signed zeros, invalid inputs and shared nodes.

```sh
cargo test --locked --features alloc --test real -- separation::
cargo test --locked --features alloc --lib real::separation
```
