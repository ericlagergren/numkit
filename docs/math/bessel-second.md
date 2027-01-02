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

The logarithmic series applies for 10⁻¹⁰⁰⁰ ≤ x ≤ 672 for Y and
10⁻¹⁰⁰⁰ ≤ x ≤ 336 for K. Above 672, Y uses a
[Hankel expansion](bessel-wave.md) for adjusted exponents through
1,572,864. K retains the series limit. Both support |n| ≤ 64 and
1 through 256 significant digits. Exceeded work limits and unresolved
rounding return quiet NaN with `INSUFFICIENT_STORAGE`. There is no
formal proof of correct rounding.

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

Stop before term m when x ≤ m+1 and aₘ < 10^(−p−8) for p working
digits. Then a_(m+j) ≤ aₘ/4ʲ. Throughout the series domain |L| < 2,305 and
m ≤ 2,016, so Hₘ ≤ 1 + ln(m) < 9 and |L−H_(m+j)| < 4,000+j. After extracting aₘ/4ʲ, both
tails have term magnitudes bounded by
`(1+2(m+1)·4001)(1+j)²`. Since the sum of (1+j)²/4ʲ for j ≥ 0
is less than 3, and 3(1+2·2017·4001) < 10⁸, a strict absolute
bound for either tail is 10⁸ aₘ. This is an absolute bound on F
and G before division and recurrence. Propagate the resulting intervals
through both operations.

For tiny x and positive n set A = 2^(n−1) (n−1)! / xⁿ. The ratio Kₙ/A
is the average of exp(−x²/(4t)) with respect to the density
t^(n−1) exp(−t)/Γ(n) for t > 0. The inequality 0 < 1−exp(−v) < √v
for v > 0 gives

```text
0 < (A−Kₙ)/A < x Γ(n−1/2)/(2 Γ(n)) ≤ x √π/2 < x.
```

When the adjusted exponent of x is below −p−4, use these strict bounds
to preserve directed rounding just below a terminating leading term.

The unweighted sum of absolute magnitudes is I₀(x) ≤ exp(x)
< 10^(x/2). For Y reserve ceil(x/2) additional digits beyond the
usual 48 guard digits. K decays on the exp(−x) scale, so reserve
ceil(x) digits for cancellation. With 640 working digits and at most
256 requested digits, 640 − 256 − 48 = 336 places remain. This gives
the series limits of 672 and 336. These initial precision choices
do not establish accuracy by themselves. The directed intervals
include the harmonic weights and losses in the order recurrence.

Double p up to 640 working digits, with eight additional places for
constants. The [first-kind term estimate](bessel.md#guard-digits-and-tail-size)
also applies to aₘ, whose leading term is one. The index bound is
max(3·672, 2(640+8)) = 2,016. The order, argument and precision
budgets still limit this implementation under
[#1085](https://github.com/ericlagergren/numkit/issues/1085).
Require nonzero bounds of
one sign and agreement on the representation and flags from inside
the open interval. The rounded result must lie outside the open
interval to establish inexactness. Only the agreed flags reach the caller.

## Independent verification

The [generator](../../tools/bessel_second.py) uses python-flint 0.9.0
at 560 decimal digits, increasing to 2,250 digits at 10⁻¹⁰⁰⁰. The
[tests](../../crates/numkit/tests/bessel_second.rs) compare both
[Arb endpoints](../../crates/numkit/tests/bessel_second.txt) in ten
modes at 40 digits, plus 256-digit results at x = 64. Cases cover
zeros of Y, order recurrences, signs, exponent limits, traps and
unresolved rounding.

The [large-argument tests](../../crates/numkit/tests/bessel_large.rs)
check Y₀ and Y₁ at 96 in all modes with 39 digits, arguments on either
side of the 31st positive zero of Y₁, and 256-digit results at both
series limits. See the [generation commands](bessel.md#guard-digits-and-tail-size).

```sh
python3 -B tools/bessel_second.py
cargo test --locked -p numkit --features special --test bessel_second
```
