# Digamma on measured real sets

[`RealSet::digamma_at(p)`](../../crates/numkit/src/real/sets/digamma.rs) encloses
ψ(x) = Γ′(x)/Γ(x) for 1 through 128 output digits. The work window
starts at −64 and includes all finite positive arguments. For example,
at five digits the image of [−0.5, 0.5] lies in
(−∞, −1.9635] ∪ [0.036489, +∞). Zero is outside the domain of ψ.

## Branches and rays

On every open branch, ψ′(x) = Σ_{j≥0} 1/(x+j)² > 0. The recurrence
ψ(x+1) = ψ(x)+1/x extends this positive-argument identity to the
negative branches. Each nonpositive integer is a simple pole of residue
−1, with limits +∞ from the left and −∞ from the right.

* Empty input stays empty. A singleton pole gives `Undefined`. With no
  pole, the two endpoint values bound the whole image.
* A pole at one endpoint gives a partial ray. A single interior pole
  gives two partial rays. They are returned separately only when
  outward rounding proves a gap. Otherwise the enclosure is `Entire`,
  even if higher precision could separate the rays.
* Two or more poles include a whole intervening branch. The image of
  the valid points then covers every real number.

Intervals and singleton balls retain their exact endpoints. Other balls
use outward endpoints at p+16 digits. Integer membership uses the
original ball. If projection adds a spurious pole, or leaves too few
guard digits in a small displacement from an integer, the projection
precision doubles up to 8192. An extra projected pole still present
at the cap gives `RealError::Unresolved` unless two genuine poles
already determine the image. Input below −64, nonfinite projection,
unrepresentable pole terms and failed logarithm certification give
`RealError::Limit`. Other arithmetic errors propagate.

## Finite endpoint bounds

The [endpoint kernel](../../crates/numkit/src/real/sets/digamma/evaluate.rs) uses a signed
remainder and the certified logarithm with up to 1024 fractional places.
At w working digits it takes t = x if x ≥ 3w. Otherwise it shifts by
m = 3w+64 ≤ 1024 and evaluates

```text
t = x + m
ψ(x) = ψ(t) − Σ_{0≤j<m} 1/(x+j).
```

First form x+k directly from the original endpoint, choosing −k to
be the nearest supported pole. This preserves tiny displacements
that rounding x first could erase. All remaining denominators have
magnitude at least 1/2. Subtract the nearest pole term last to keep
the regular part separate during summation.

For positive t, [DLMF 5.9.15](https://dlmf.nist.gov/5.9.E15) gives

```text
ψ(t) = ln(t) − 1/(2t) − 2∫₀^∞ s ds / ((s²+t²)(exp(2πs)−1)).
```

Expand 1/(1+v) with v = s²/t² by a finite geometric sum. Its remainder
is the first omitted term divided by 1+v. Integration with the remaining
positive weight preserves its sign and bounds its magnitude. Each moment
is 2Γ(2r)ζ(2r)/(2π)^(2r) = |B_{2r}|/(2r), obtained by expanding
1/(exp(2πs)−1) as a sum of positive exponentials. Thus

```text
ψ(t) = ln(t) − 1/(2t) − Σ_{1≤r<M} B_{2r}/(2r t^(2r)) − R
R lies between 0 and B_{2M}/(2M t^(2M)).
```

The coefficients use exact rational Bernoulli numbers. Directed
arithmetic includes the signed remainder as soon as its bound falls
below 10^(8−w), or at M = 96. To reduce cancellation near a zero of ψ,
w starts at p+24 and can double up to 320. At this cap the result
may retain a wider enclosure. These are containment bounds with no
claim of optimal width or formal verification.

## Reproducing the evidence

From the repository root, with python-flint 0.9 installed, run

```sh
python3 tools/digamma_ranges.py | diff -u crates/numkit/tests/real/digamma_ranges.txt -
cargo test --locked --features real,solve --test real digamma::
```

The [generator](../../tools/digamma_ranges.py) samples nine ordered Arb
points on each of ten branches or subintervals and exports outward
endpoint bounds. The [tests](../../crates/numkit/tests/real/digamma.rs) check both interval and
ball representations, [MPFR points](../../crates/numkit/tests/digamma.txt), all
65 supported poles, and displacements down to 10⁻⁵⁰⁰⁰ on either side
of −8.

## Positive orders

[`RealSet::polygamma_at(n, p)`](../../crates/numkit/src/real/sets/digamma/polygamma.rs)
delegates order zero to `digamma_at(p)`. Orders 1 through 32 use the
positive-axis restriction of the [scalar method](../../docs/math/polygamma.md)
at positive precision p. Evaluating a finite positive endpoint requires
p + 64 ≤ min(`Context::MAX_PRECISION`, `u32::MAX / 3`).
`trigamma_at(p)` selects order one.
Negative nonintegers have derivatives under analytic continuation,
but are outside this API's positive-order domain. A nonempty input with
no positive point yields `Undefined`. Empty input stays empty.

For x > 0, termwise differentiation gives

```text
ψ⁽ⁿ⁾(x) = (−1)^(n+1) n! Σ_{j≥0} (x+j)^−(n+1).
```

The sums converge uniformly on any x ≥ ε > 0. Each term inside the
sum decreases with x and the first diverges at zero. Thus odd orders
decrease from +∞ and even orders increase from −∞. For input [a,b]
with b > 0 the finite bound at b is rounded down for odd n and up for
even n. When a ≤ 0 that is the sole finite bound of a partial ray.
For a > 0 the opposite rounding direction at a gives the other end.

Intervals and singleton balls retain their exact endpoints. For a ball
of center c and radius r, compare c directly with −r and r to classify
coverage before forming c+r upward and, only when c > r, c−r downward
at p+16 digits. Monotonicity carries these wider argument bounds through
the same directed evaluations.

The scalar kernel checks rounding agreement using directed sums and
a signed Euler–Maclaurin remainder. It starts at p + 24 digits and
increases the working precision and term counts as needed within the
scalar kernel's index and storage bounds. Extreme arguments
use a leading term with a strictly positive relative correction to
its magnitude. If the magnitude is smaller than the least positive
subnormal δ, floor and ceiling yield [0, δ] for odd orders and
[−δ, −0] for even orders. This preserves containment under underflow.
Overflow including directed saturation, a failed scalar evaluation
or loss of a positive projected endpoint produces `RealError::Limit`.

The [tests](../../crates/numkit/tests/real/polygamma.rs) check the factorial recurrence,
independent [mpmath points](../../crates/numkit/tests/polygamma.txt) and both
input representations at every positive order. Reproduce the
[Arb Hurwitz zeta references](../../tools/polygamma_ranges.py)
from the repository root with python-flint 0.9.

```sh
python3 tools/polygamma_ranges.py | diff -u crates/numkit/tests/real/polygamma_ranges.txt -
cargo test --locked --features real,solve --test real polygamma::
```
