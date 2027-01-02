# Checking a polynomial minimax claim

With `alloc`, [`RationalPolynomial::certify_minimax`](../../crates/numkit/src/polynomial/rational/minimax.rs)
checks a polynomial q **and** an asserted maximum absolute error E.
The target f, candidate q, E and the closed interval endpoints are
rational data. The competing polynomials may have **real** coefficients.

For example, on [−1, 1] the polynomial 2x²+x−1 takes its minimum −9/8
at −1/4 and its maximum 2 at 1. Their midpoint 7/16 is the best
constant. The error is half their difference, 25/16.

```rust
use numkit::{Rational as Q, RationalPolynomial as P};

let target = P::new([2, 1, -1].map(Q::from_integer));
let best = P::new([Q::new(7, 16)?]);
let error = Q::new(25, 16)?;
let domain = -Q::ONE..=Q::ONE;
let answer = target.certify_minimax(&best, 0, &error, domain.clone(), 0)?;
assert_eq!(answer, Some(true));
assert_eq!(target.certify_minimax(&best, 0, &Q::ONE, domain, 16)?, Some(false));
# Ok::<(), numkit::ConversionError>(())
```

## Interpreting a result

| Result | Meaning |
| --- | --- |
| `Ok(Some(true))` | q minimizes uniform error at the requested degree limit m and its error is E. |
| `Ok(Some(false))` | The pair fails. The degree can be excessive, q can be suboptimal, or E can be wrong. |
| `Ok(None)` | The current split budget left contacts together in an open interval. Increase the budget to separate them. |
| `Err(Invalid)` | E is negative or the interval endpoints are equal or reversed. |
| `Err(Range)` | The required contact coefficient array exceeds the platform's allocation size limit. |

The caller supplies both the candidate and the claimed error. A
best approximant or its error can be irrational. This check alone
cannot produce a candidate or find an unknown error.

## Why the test is exact

Reject a candidate of degree above m. If E is zero the polynomials
must coincide, since the interval has positive length. If f itself
has degree at most m, zero is the only possible optimum. This covers
constant residuals, including ones identically equal to ±E.

For positive E let r = f − q. A contact is a real root of

    g = (r − E)(r + E).

The remaining case has degree(f) > m, so r is nonconstant. Use
[Sturm isolation](rational-isolation.md) on g to find the contacts
in order. Endpoint roots are separate points. Each interior contact
must have even multiplicity. Otherwise g changes sign, so |r| exceeds
E on one side. Endpoint multiplicities need no such restriction.

The two factors have no common root. Count the roots of r − E in
each region, preserving its open or closed ends. A count of one
identifies a positive contact. A count of zero identifies a negative
contact. Group consecutive equal signs into one run.

The Chebyshev alternation theorem requires at least m+2 alternating
contacts for the best approximation of degree at most m. This uses
the **requested degree limit**, even if q has lower degree. If that
many runs occur, there are opposite signs, so r vanishes between
two contacts. There g is strictly negative. Since no interior root
changes its sign, g ≤ 0 everywhere and |r| ≤ E. The contacts attain
E, so the alternation theorem also proves optimality.

For a direct sufficiency argument, a strictly better polynomial
would have to differ from q with alternating signs at those m+2
points. The difference would then have at least m+1 distinct roots
despite having degree at most m.

## Work and limits

For a nontrivial check the contact polynomial has twice the target
degree. A target with n coefficients needs 2n−1 contact coefficients.
The size check on this array is a machine limit and does not guarantee
that enough memory is available. The requested degree m can be as
large as `usize::MAX`. Only when m < n−1 do we need to compute m+2.

The caller's split budget is shared by all contacts. The search
allocates regions as needed and stops when the order is known.
The width target is the original domain width. One distinct root
in an open region already suffices, even if that root is irrational.
A zero budget still gives the exact number of contacts. If fewer than
m+2 exist the answer is false regardless of the remaining ambiguity.

Two Sturm counters suffice. A split takes two rank queries, and each
isolated contact needs one query of the positive factor. These counts
do not bound the cost of each integer operation. Sturm chain storage
can grow quadratically in degree, integer coefficients grow during
factorization and endpoint bit lengths increase with subdivision depth.
Even a zero split budget can require substantial work. Bound the input
degree, rational sizes and split budget when accepting untrusted data.
The historical `MAX_MINIMAX_*` constants no longer restrict requests.

The [tests](../../crates/numkit/tests/rational_minimax.rs) cover
repeated endpoint contacts, irrational interior contacts, extra runs,
interior crossings, Chebyshev alternation through degree 18, large
rational inputs and two contacts that separate after 4,097 splits.

```sh
cargo test --locked -p numkit --features alloc --test rational_minimax
```
