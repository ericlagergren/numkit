# Standard Cauchy probabilities on measurements

[`cauchy_cdf_at` and `cauchy_sf_at`](src/sets/cauchy.rs) enclose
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

Use the [certified odd series and Machin formula](src/series.rs).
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

The [tests](tests/cauchy.rs) use consecutive rational partial sums
and π/4 = atan(1/2) + atan(1/3) to check both tails around the formula
boundaries and for large inputs. They cover symmetry, measurements
across zero and exponent limits, including reciprocal underflow.

Run `cargo test --locked -p numkit-real --test cauchy`.
