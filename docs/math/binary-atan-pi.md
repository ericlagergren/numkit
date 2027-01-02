# Binary inverse circular functions in half-turns

[`binary::Context::atan_pi` and `atan2_pi`](../../crates/numkit/src/binary/float/math/atan_pi.rs)
return atan(x)/π and atan2(y,x)/π. The `Float` methods use the default
context. Both operations round directly in half-turns. The one-argument
form uses (y,x) = (argument,1).

## Signs and exact values

After NaN propagation, the sign always follows y. Use these cases
in order. A negative x includes −0.

| Inputs | Magnitude for positive x or +0 | Magnitude for negative x |
| --- | --- | --- |
| y = ±0, or x infinite and y finite | 0 | 1 |
| x = ±0, or y infinite and x finite | 1/2 | 1/2 |
| Equal nonzero magnitudes, including two infinities | 1/4 | 3/4 |

These results still use the destination rounding rule. For example
3/4 is a midpoint at one bit of precision.

For finite, nonzero arguments let θ = atan2(y,x) and r = y/x.
If θ/π were rational, z = exp(2iθ) would be a root of unity. The
algebraic integer z + 1/z = 2 cos(2θ) = 2(1−r²)/(1+r²) is rational
and hence an integer between −2 and 2. The only possible finite
squares r² are 0, 1/3, 1 and 3. A nonzero rational r leaves only 1.
Thus all remaining answers are irrational, ruling out exact values
and midpoint ties.

## Reduction

Let u and v be the smaller and larger input magnitudes and let g be
their adjusted exponent gap. For g = 0 or 1 the ratio u/v exceeds
1/4. Scale both by the same power of two to put v in [1,2). Bound

```text
t = (v−u)/(v+u) < 3/5,
atan(u/v) = π/4 − atan(t).
```

Subtract the two scaled inputs directly so that a small difference
survives even when a rounded u/v would equal one. For g ≥ 2 instead
use t = u/v < 1/2. Normalize u and v independently and keep the
factor 2^−g separate. Each quotient uses the upper denominator for
its lower bound and the lower denominator for its upper bound.

With h = atan(t)/π, the magnitude follows from the quadrant.

| Larger magnitude | Sign of x | g ≤ 1 | g ≥ 2 |
| --- | --- | --- | --- |
| x | positive | 1/4 − h | h |
| x | negative | 3/4 + h | 1 − h |
| y | positive | 1/4 + h | 1/2 − h |
| y | negative | 3/4 − h | 1/2 + h |

## Bounds and projection

Compute atan(t)/t = 1 − t²/3 + t⁴/5 − … with directed binary
arithmetic. Successive term magnitudes have ratio below 9/25.
Once the upper bound on t^(2j) falls below 2^−w for w working
bits, enclose the result between the partial sums just before and
after that term. No estimate of an unknown tail sign is needed.

The [shared Chudnovsky bounds](../../crates/numkit/src/math/work.rs)
enclose π in units of 2^−w using binary splitting, an integer square
root and directed error bounds. Divide the normalized atan bounds
by the opposite π endpoints before restoring
the factor 2^−g, if any. Even twice the largest possible gap is at
most 4 × `MAX_EXPONENT` + 8 × `binary::Context::MAX_PRECISION`, within a signed
64-bit exponent. A distant term affects only the guard and sticky
bits in the final addition. No alignment allocates g bits.

Apply the sign of y to both the center and the signed correction.
Round their sum for each endpoint in a private copy of the destination.
Require identical representations and flags including `INEXACT`.
This preserves tininess before rounding even at a normal boundary.
The working precision starts at p+32 and doubles up to
`binary::Context::MAX_PRECISION`. An exact context off the axes and
diagonals, lack of a guard bit, unavailable temporary storage or
unresolved refinement returns NaN with `INSUFFICIENT_STORAGE`.

## Inverse sine and cosine

[`asin_pi` and `acos_pi`](../../crates/numkit/src/binary/float/math/atan_pi/arcs.rs)
give the principal angles in [−1/2,1/2] and [0,1] respectively.
Inputs outside [−1,1] raise `INVALID_OPERATION`. NaNs propagate.

| Input | asin(x)/π | acos(x)/π |
| --- | --- | --- |
| −1 | −1/2 | 1 |
| −1/2 | −1/6 | 2/3 |
| ±0 | ±0 | 1/2 |
| 1/2 | 1/6 | 1/3 |
| 1 | 1/2 | +0 |

These are all rational results. If θ/π is rational, exp(iθ) is a
root of unity. Then both 2 cos θ and 2 sin θ are algebraic integers
by summing or subtracting conjugates and multiplying by −i for sine.
Here 2x is rational, hence an integer from −2 through 2. At ±1/2 the
repeating binary quotients follow division, with `INVALID_OPERATION`
in an exact context.

For each other input enclose r = √(1−x²) and apply the polar bounds.

```text
asin(x) = atan2(x,r)
acos(x) = atan2(r,x)
```

A fused multiply-add computes 1−x² with one directed rounding.
This preserves the difference near ±1, where a rounded square
could equal one. Two directed square roots use the integer root and
exact square test for a sticky bit. The radicand stays positive and
normal in the working contexts. For |x| ≥ 1/2 the spacing to 1 is
at least 2^−pₘₐₓ, where pₘₐₓ is `binary::Context::MAX_PRECISION`.
For smaller x the radicand exceeds 3/4.
The fused product needs at most twice the input significand width.
The adder uses sticky alignment for a tiny square.

As r varies, the derivative of atan2(x,r) has sign −sign(x) and
that of atan2(r,x) has sign(x). Choose the two polar endpoints in
this order, allowing them to use different reductions or lie exactly
on a diagonal. They share the same integer π bounds for this attempt.
Each endpoint keeps its own center and signed correction until the
destination projection. The same refinement and work limits apply
as for the inverse tangents.

## Verification

The [generator](../../tools/binary_atan_pi.py) calls MPFR 4.2
`atanpi`, `atan2pi`, `asinpi` and `acospi` with directed rounding. It checks
each bracket against the Arb angle in radians divided by π and
retains adjacent 440-bit binary bounds. The
[tests](../../crates/numkit/tests/binary_atan_pi.rs) compare values
and flags for 152 brackets in ten modes at six precisions, including
one bit. Additional cases cover signed origins, exact diagonals,
infinities, sparse extremes, traps and inputs 2^−4096 from ±1.
The generator uses python-flint 0.9.0.

```sh
python3 -B tools/binary_atan_pi.py | diff -u crates/numkit/tests/binary_atan_pi.txt -
cargo test --locked -p numkit --features alloc --test binary_atan_pi --test math_constants
```
