# Integer-order Bessel functions of the second kind

With `special`, [`Context::bessel_y(n,x)` and `Context::bessel_k(n,x)`](../../crates/numkit/src/math/neumann.rs)
take an `i32` order and a decimal operand. Both return `Decimal`. At
order zero and x = 1, Y₀ is about 0.088257 and K₀ is about 0.421024.

| Input or transformation | Yₙ | Kₙ |
| --- | --- | --- |
| Positive finite x | Ordinary second kind | Modified second kind |
| Negate n | Multiply by (−1)ⁿ | Unchanged |
| Either zero, n ≥ 0 | −∞ with division by zero | +∞ with division by zero |
| +∞, n ≥ 0 | +0 | +0 |
| Negative nonzero x | Invalid operation | Invalid operation |

At zero use the right-hand limit. Apply the order symmetry also at
zero and infinity. NaNs propagate, quieting signaling inputs with
`INVALID_OPERATION`.

The logarithmic series handles arguments comparable to the requested
precision. Larger arguments use a [Hankel expansion](bessel-wave.md)
for Y and a real-axis Laplace expansion for K. The kernels refine until
rounding and inexactness are decided or working storage is exhausted.
An exact context gives quiet NaN with `INSUFFICIENT_STORAGE` for
nonzero finite arguments.

## Starting orders and recurrence

Write L = γ + ln(x/2) and let Hₖ be the kth harmonic number with H₀ = 0.
Use [integer bounds on γ and π/2](constants.md) and the
[logarithm bounds](certified-log.md) for ln(x) and ln(2). Define

```text
aₖ = (x/2)^(2k) / (k!)²
F  = sum_(k≥0) σ^k aₖ (L−Hₖ)
G  = sum_(k≥0) σ^k aₖ (1 + 2k(L−Hₖ)) = x F'(x).
```

For σ = −1 the logarithmic series gives Y₀ = 2F/π and Y₁ = −2G/(πx).
For σ = +1 it gives K₀ = −F and K₁ = G/x. Advance by

```text
Y_(j+1) = (2j/x) Y_j − Y_(j−1)
K_(j+1) = (2j/x) K_j + K_(j−1).
```

Use interval arithmetic through all steps, including the recurrence.
Y can lose digits near a zero and K can suffer severe cancellation
for large x.

## Error bounds and work limits

After x ≤ m+1, the unweighted magnitudes satisfy
`a_(m+j) ≤ a_m/4^j` for j ≥ 0. At that point the working interval
for `L−H_(m−1)` gives B ≥ 1 + |L−H_(m−1)|. Each subsequent harmonic
update adds at most one to its absolute value, so
`|L−H_(m+j)| ≤ B(1+j)`. Also `m+j ≤ m(1+j)` for m ≥ 1. Thus the
omitted magnitudes of both F and G are at most
`a_m (1+2mB) (1+j)^2/4^j`. The sum of the geometric weights is
80/27, so the code uses an outward bound of `3a_m (1+2mB)` and
stops when it falls below the working unit.

For tiny x and positive n set A = 2^(n−1) (n−1)! / xⁿ. The ratio Kₙ/A
is the average of exp(−x²/(4t)) with respect to the density
t^(n−1) exp(−t)/Γ(n) for t > 0. The inequality 0 < 1−exp(−v) < √v
for v > 0 gives

```text
0 < (A−Kₙ)/A < x Γ(n−1/2)/(2 Γ(n)) ≤ x √π/2 < x.
```

When the adjusted exponent of x is below −p−4, use these strict bounds
to preserve directed rounding just below a terminating leading term.

Both K and Y use a separately stored power of ten near zero, where an
intermediate reciprocal can exceed the normal work exponent range. The
K bound above gives Kₙ > x^(−n)/2 for n ≥ 1 and x < 1/2.
For Y, when x < 0.01, let r = x²/4. Since aₖ ≤ r^k, Hₖ ≤ k,
|L| > 1 and `x|L| ≤ x+sqrt(x) ≤ 0.11`, summing the geometric
bounds gives F < 0, x|F| < 1/2 and |G−1| < 1/2. In particular,
−Y₁ > 1/(4x) and −Y₁ > −Y₀ > 0. If Aⱼ = −Yⱼ ≥ Aⱼ₋₁ > 0,
then Aⱼ₊₁ ≥ (2j/x−1)Aⱼ > Aⱼ/x. Thus Yₙ < −x^(−n)/4 for
n ≥ 1. These inequalities decide overflow before the order recurrence
when x is small enough.

Start at the requested precision plus 48 digits. Reserve ceil(x/2)
additional digits for Y's logarithmic series and ceil(x) for K's series.
The former accounts for absolute term growth up to exp(x). The latter
also accounts for the expected decay exp(−x). Verify the resulting
rounding independently of these initial precision estimates. Double the
working precision on a miss. When the chosen large-argument expansion has
an error floor, this refinement eventually switches to the convergent
series. Require nonzero bounds of one sign and agreement on the value
and flags from inside the open interval. The rounded result must lie
outside the open interval to establish inexactness.

## Positive real expansion for K

For x > 0 the [normalized Laplace integral](bessel-wave.md) has
`(1+t/(2x))^(n−1/2)` in place of the complex factor. For n = 0, 1 and
k ≥ 1, its kth derivative has constant sign and magnitude bounded by
its value at t = 0. The signed Taylor remainder is therefore bounded
by the first omitted term after gamma integration. The same term
magnitudes as on the imaginary axis apply, with signs alternating from
negative at the first term of K₀ and from positive for K₁. Use this
expansion when x > 16 times the working precision. Apply the positive
order recurrence before multiplying by `sqrt(π/(2x)) exp(−x)`. Keep
the exponent of exp(−x) separate until the destination rounding.

For independently decidable underflow, use
`K_n(x)=∫ exp(−x cosh(t)) cosh(nt) dt` over t ≥ 0. With
cosh(t) ≥ 1+t²/2 and cosh(nt) ≤ exp(nt), completing the square and
extending the Gaussian integral gives
`K_n(x) < exp(−x+n²/(2x)) sqrt(2π/x)`. For x ≥ max(1,2n) this is
below `3 exp(−7x/8)`. If x ≥ 4(2−Etiny) as well, the bound is below
one tenth of the smallest positive destination value.

The [Z3 checks](../../proofs/bessel_second.py) cover the harmonic
and derivative tail inequalities, the Laplace coefficient signs
and the sparse underflow test.

## Independent verification

The [generator](../../tools/bessel_second.py) uses python-flint 0.9.0
at 1,250 decimal digits, increasing to 2,250 for the tiny arguments. The
[tests](../../crates/numkit/tests/bessel_second.rs) compare both
[Arb endpoints](../../crates/numkit/tests/bessel_second.txt) in ten
modes at 40 digits, and 390-digit results at x = 337 and 16384.125. Cases cover zeros
of Y, orders above 64, signs, tiny and sparse arguments, exponent
limits, traps and refinement past the former working limit.

The [large-argument tests](../../crates/numkit/tests/bessel_large.rs)
check Y₀ and Y₁ at 96 in all modes with 39 digits, arguments on either
side of the 31st positive zero of Y₁, and 256-digit results at both
series limits. See the [generation commands](bessel.md#guard-digits-and-tail-size).

```sh
python3 -B tools/bessel_second.py
cargo test --locked -p numkit --features special --test bessel_second
```
