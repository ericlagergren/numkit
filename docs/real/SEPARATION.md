# Proving zero for expressions with square roots

The [adaptive evaluator](../../crates/numkit/src/real/adaptive.rs) can prove
that `sqrt(5 + 2 sqrt(6)) − (sqrt(2) + sqrt(3))` is zero even when
independent interval evaluations keep straddling zero. It uses a lower
bound for the magnitude of any nonzero result. The same test applies to
the temporary difference used by `compare`.

The [proof](../../crates/numkit/src/real/separation.rs) covers integers
and `Rational` leaves, exact endpoints, quadratic surds, negation,
addition, subtraction, multiplication, division, integer powers and
principal roots. It runs after ordinary interval evaluation at each
supported node. Domain checks come first. Proving zero inside a larger
expression can expose a zero divisor.

## A bound for every conjugate

Represent a value conceptually as a/b for algebraic integers a and b,
with b nonzero. Store only two integer exponents A and B such that
every conjugate of a has magnitude at most Rᴬ and every conjugate of b
has magnitude at most Rᴮ for endpoint radix R. A rational leaf uses the component bit lengths,
with B = 0 for a unit denominator. Negating the numerator preserves its
bound. For a second input c/d with bounds C and D, use these rules.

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
at most R^((N−1)A). Dividing the resulting lower bound on |a| by the
upper bound on |b| gives

    |a/b| ≥ R^(−E),     E = (N−1)A + B.

More generally the kth root has numerator exponent ⌈(A+(k−1)B)/k⌉,
denominator exponent B and degree factor at most k. Integer powers multiply
the exponents by the absolute power, swapping numerator and denominator
for negative powers.

## Strict endpoint test

First require a non-singleton interval containing zero. For each nonzero
endpoint x, an adjusted exponent strictly less than −E gives |x| < R⁻ᴱ.
The strict test on both sides excludes every nonzero answer. Zero
endpoints pass directly. The evaluator returns one canonical positive
zero. It can also test a finite radix fraction inside an interval by
applying the same proof to the difference and bounding that difference
by the interval width.

## Work and storage

The evaluator caches the height and degree information alongside each
node's interval across passes. Each node tracks its distinct radical
extensions by identity. Shared roots contribute once to the degree.
A long chain of roots can require quadratically many map entries across
the cache, and unrelated roots can increase the required precision
exponentially. Unsupported expressions or inconclusive bounds retain the
ordinary enclosure.

[Tests](../../crates/numkit/tests/real/separation.rs) exercise both radices,
nearby unequal expressions, canonical zero, invalid inputs and shared nodes.

```sh
cargo test --locked --features alloc --test real -- separation::
```
