# Standard Cauchy probabilities on measurements

[`cauchy_cdf_at` and `cauchy_sf_at`](../../crates/numkit/src/real/sets/cauchy.rs) enclose
Pr(X ≤ t) and Pr(X > t) for location zero and scale one. Every real t
is valid. Empty measurements stay empty. Precision p is 1 through
4,096 significant digits, checked before testing for empty input.

## Endpoint calculations

The CDF 1/2 + atan(t)/π is increasing. Strict survival is decreasing.
For each relevant endpoint use x = |t|. The smaller probability Q(x)
is the survival value at x, equivalently the CDF at −x.

| x | Q(x) |
| --- | --- |
| 0 through 1/2 | 1/2 − atan(x)/π |
| Between 1/2 and 2 | 1/4 − atan((x−1)/(x+1))/π |
| 2 and above | atan(1/x)/π |

The middle line follows from the tangent subtraction formula at π/4.
The last uses atan(x) + atan(1/x) = π/2 for positive x. At zero and
one take exact 1/2 and 1/4 before final rounding. All arctangent
arguments have magnitude at most 1/2. Intersect Q with [0, 1/2] and
subtract from one only when evaluating the larger probability.

Use the [certified odd series and Machin formula](../../crates/numkit/src/real/series.rs).
After the first omitted term each successive absolute term is at
most a quarter of the previous one. The implementation bounds the
remainder by twice the first omitted magnitude. Its stopping test is
absolute, so use w = p + ceil(p/2) + 16 working digits to reduce loss
of relative accuracy in a small reciprocal. For example, a first
omitted cubic of order 10^(−w) can give relative error of order
10^(−2w/3). Containment follows from the outward remainder and
arithmetic bounds, independently of the guard digits.

At most two series for π and one for each endpoint require at most
4(4w + 9) metered terms in total. Nonzero-radius balls must admit
finite outward endpoints at working precision. For interval endpoints
and zero-radius balls take the reciprocal before context rounding in
the last case above. Even if this underflows, the directed interval
retains an upper bound. A zero lower bound is possible. Arithmetic
and series limits propagate. Bounds need not be adjacent.

## Independent checks

The [tests](../../crates/numkit/tests/real/cauchy.rs) use consecutive rational partial sums
and π/4 = atan(1/2) + atan(1/3) to check both tails around the formula
boundaries and for large inputs. They cover symmetry, measurements
across zero and exponent limits, including reciprocal underflow.

Run `cargo test --locked --features real,solve --test real cauchy::`.

## Inverse probabilities

[`cauchy_inv_at` and `cauchy_isf_at`](../../crates/numkit/src/real/sets/cauchy/inverse.rs)
take measured probabilities p in the open interval (0, 1). Empty
input stays empty. A measurement meeting only an excluded endpoint
is undefined. If interior probabilities are present, contact with
zero gives a left ray for the inverse CDF, contact with one a right
ray, and contact with both the entire line. These are partial images.
Inverse survival negates the results and reverses their order.

Intervals compare exactly with zero and one. A ball with center c ≤ 0
misses the domain when its radius r ≤ |c|. For c ≥ 1, floor(c−r) ≥ 1
at working precision iff c−r ≥ 1 because one is representable. For
an intersecting ball, use exact membership at zero and one to decide
which limits to include. Rounding to an endpoint cannot by itself
turn a finite quantile into a ray.

On the middle half use tan(π(p−1/2)). Below 1/4 use −1/tan(πp) and
above 3/4 use −1/tan(π(p−1)). At 1/4, 1/2 and 3/4 the exact inverse
CDF is −1, 0 and 1 respectively. Form each difference from the
original measurement so tiny offsets survive, using a single rounded
`DecimalSum` for three nonzero terms. Its span limit applies.

Angles have magnitude at most π/4 before rounding. The sine/cosine
series bounds the first omitted term and the remaining tail before
undoing any half-angle reduction. Allow w = 2p_out + 24 working
digits for p_out in 1 through 4,096, since an absolute quadratic
remainder can lose half the relative digits near zero. Two series for
π and one per endpoint use at most 4(4w + 9) metered terms. If a
tangent enclosure in either reciprocal contains zero, evaluation
returns `RealError::Unresolved`. Arithmetic and series errors
propagate. Finite endpoints need not be adjacent.

The [inverse tests](../../crates/numkit/tests/real/cauchy_inverse.rs) cover algebraic eighths,
the [scalar reference table](../../crates/numkit/tests/cauchy_distribution.txt),
tiny positive gaps from 0, 1/2 and 1, and open endpoint contacts.
Run `cargo test --locked --features real,solve --test real cauchy_inverse::`.
