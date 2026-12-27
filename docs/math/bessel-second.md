# Integer-order Bessel functions of the second kind

With `alloc`, [`Context::bessel_y(n,x)` and `Context::bessel_k(n,x)`](../../crates/numkit/src/math/neumann.rs)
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

The finite positive domain is 10⁻¹⁰⁰⁰ ≤ x ≤ 64, |n| ≤ 64 and 1 through
256 significant digits. Exceeded work limits and unresolved rounding
return quiet NaN with `INSUFFICIENT_STORAGE`. There is no large-argument
asymptotic expansion or formal proof of correct rounding.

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
digits. Then a_(m+j) ≤ aₘ/4ʲ. Throughout the domain |L| < 2,305 and
m ≤ 1,024, so |L−H_(m+j)| < 4,000+j. After extracting aₘ/4ʲ, both
tails have term magnitudes bounded by
`(1+2(m+1)·4001)(1+j)²`. Since the sum of (1+j)²/4ʲ for j ≥ 0
is less than 3, a strict absolute bound for either tail is 10⁸ aₘ.

For tiny x and positive n set A = 2^(n−1) (n−1)! / xⁿ. The ratio Kₙ/A
is the average of exp(−x²/(4t)) with respect to the density
t^(n−1) exp(−t)/Γ(n) for t > 0. The inequality 0 < 1−exp(−v) < √v
for v > 0 gives

```text
0 < (A−Kₙ)/A < x Γ(n−1/2)/(2 Γ(n)) ≤ x √π/2 < x.
```

When the adjusted exponent of x is below −p−4, use these strict bounds
to preserve directed rounding just below a terminating leading term.

Start p at the requested precision plus 48 digits. Double up to 640
working digits, with eight additional places for constants. Each
attempt allows up to 1,024 series steps. Require nonzero bounds of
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

```sh
python3 -B tools/bessel_second.py
cargo test --locked -p numkit --features alloc --test bessel_second
```
