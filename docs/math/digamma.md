# Real digamma

[`Context::digamma`](../../crates/numkit/src/math/gamma/digamma.rs) computes
ψ(x) = Γ′(x)/Γ(x) for real decimal operands under `alloc`. Negative
integers and negative infinity are invalid. At ±0 the result is ∓∞
with division by zero. Positive infinity maps to itself. NaNs follow
the context's propagation rule.

For higher derivatives at positive arguments, see
[trigamma and polygamma](polygamma.md).

## Evaluation

See [directed Stirling bounds](gamma.md) for the shared coefficient
recurrence, reflection, pole treatment and final rounding test.

### Decimal context near a pole

Write x = −k + d, where k is a nonnegative integer and d is exact
and nonzero. The shortcut requires e = floor(log₁₀ |d|) < −p−48,
where p is the destination precision. Recurrence gives

    ψ(x) = −1/d + B,
    B = ψ(1+d) + Σ 1/(j−d),   1 ≤ j ≤ k.

Here −0.61 < ψ(1+d) < −0.49. Indeed, 0.5 < γ < 0.6 follows by
bounding γ between H₂₅−ln 26 and H₂₅−ln 25. The derivative of ψ
is less than 3 on [0.99, 1.01] by the integral test below, and
|d| < 10⁻⁴⁹. Thus B is strictly negative at k = 0. For k ≥ 1 the
first summand exceeds 0.99, so 0 < B < 2Hₖ ≤ 2(1+ln k). A nonzero
pole index extracted by quantization must be finite in the default
exponent range, hence k < 10^(10¹⁸). In all cases |B| < 10¹⁹.

Write |d| = C × 10^(e−n+1) with n coefficient digits. Scale the result
by 10^e so that the leading magnitude r = 10^(n−1)/C lies in (0.1, 1]
and the correction has magnitude below 10^(e+19). The normalized
magnitude stays within (0.01, 10). In this range all p-digit values,
decade transitions and midpoints are on the grid of step 10^(−p−2).
This includes the last finite value and the boundary for rounding
into the next decade. Divide toward zero at w = p+24 digits.

- **Exact division.** The scaled reciprocal and every destination
  boundary are on the grid of step 10^(−w). The correction is strictly
  smaller than that step since e ≤ −p−49. To preserve its side,
  `near` substitutes a nonzero displacement of the same sign. If the
  scaled reciprocal's stored exponent is q, the substitute is smaller
  than 10^min(q,−p−2). Both the reciprocal and every relevant boundary
  are multiples of this last unit. Neither displacement can cross a
  distinct boundary.
- **Inexact division.** The distance from r to either endpoint of its
  open w-place cell is at least 1/(C × 10^w), by clearing denominators.
  If −e ≥ w+n+19 the correction is strictly smaller than that distance.
  Keep the truncated significand with a sticky bit for the remaining
  nonzero fraction of a unit. If this test fails, use directed
  refinement. For example at d = (1+10⁻⁶⁰) × 10⁻⁵¹ and k = 0 the
  correction actually moves the magnitude across 10⁵¹.

If the displacement cannot be extracted exactly, the workspace is too
wide or division fails to produce the required digits, the shortcut
also defers to directed refinement. That path can return
`INSUFFICIENT_STORAGE` if it cannot resolve the rounding.

For e < −MAX_EXPONENT−1, r−0.1 ≥ 1/(10C) > 10^(−n−1).
The shortcut requires n ≤ Context::MAX_PRECISION < 10¹⁷, so even
after the correction the magnitude exceeds 10^(MAX_EXPONENT+1).
Signal overflow directly. The adjacent decade still needs the grid
test because a carry can depend on the rounding mode and sign.

In either grid case the strict displacement rules out an exact p-digit
result. Normal precision rounding therefore raises `ROUNDED` and
`INEXACT`. An overflow also raises `OVERFLOW` even if the chosen mode
returns the largest finite value. A finite inexact result already
has p digits, so clamping does not require extra zeros. A near-pole
result cannot be subnormal since its magnitude exceeds one and
the minimum normal adjusted exponent is nonpositive.

The [decimal tests](../../crates/numkit/tests/digamma.rs) use exact
inequalities at the extreme exponent. For ordinary exponents the
[generator](../../tools/digamma_poles.py) checks directed MPFR bounds
on both sides of poles, at both cutovers and near a zero of ψ where
subnormal or signed-zero results are possible. Each bound must give
the same libmpdec result and flags in all ten modes.

```sh
python3 -B tools/digamma_poles.py | diff - crates/numkit/tests/digamma_poles.txt
cargo test --locked -p numkit --no-default-features --features alloc --test digamma
```

## BID and DPD words

All ten word formats expose const `digamma()` (ties to even) and
`digamma_round(mode)`. Generic callers can use
`DecimalInterchange::digamma_round`. The `InterchangeContext::digamma`
method records the status. These APIs follow the same domain and
special cases as the decimal context. They use the
[fixed workspace](../../crates/numkit/src/interchange/transcendental/gamma/digamma.rs)
without allocation.

### Recurrence and reflection

For a = |x| compute H = ψ(1+a). At a < 256 shift 1+a to z ≥ 256,
subtracting at most 255 reciprocals. Otherwise expand at z = a and add
1/a by changing the sign of the half term. Evaluate the first 29 terms
of the correction above using the [log-gamma](log-gamma.md) coefficients
multiplied by 2k−1. The error in this correction sum lies between the
first omitted term B₆₀/(60 z^60) and zero for real positive z
([DLMF 5.11(ii)](https://dlmf.nist.gov/5.11#ii)). Its magnitude is below
10^−111. The largest coefficient is below 10^32. The products of
128-place magnitudes before rescaling use fewer than 300 decimal digits
and fit in 1024 bits.

For positive x subtract 1/a from H. For negative nonintegers add
π cot(πa). Let f be the distance to the nearest integer. The cotangent
is negative when the fractional part exceeds 1/2 and zero at 1/2.
Put d = 1/2 − f, S(t) = sin(πt)/(πt) with S(0) = 1. Then

    |π cot(πa)| = π d S(d) / (f S(f)).

Use the normalized sine enclosure from log-gamma for both distances.
The exact reduction is available when a ≥ 0.1. Otherwise f = a and
we use its original mantissa directly. Factor out the decade of 1/f
before adding H to avoid overflow at a pole. Check sign, strict
exclusion of exact results, and agreement of both endpoint roundings
as in log-gamma. Severe cancellation close to a zero of ψ can return a
quiet NaN with `INSUFFICIENT_STORAGE`.

### Very small arguments

Write a = m × 10^e with 1 ≤ m < 10. At e ≤ −75 use

    ψ(x) = −1/x + ψ(1+x),     |ψ(1+x) + γ| ≤ 3a.

Indeed, ψ′(u) is the sum of (u+n)^−2 over nonnegative n. For u ≥ 0.99
it is at most 1/u² + 1/u < 3 by the integral test. The correction
ψ(1+x) is strictly between −1 and 0. For −149 ≤ e ≤ −75 use directed
division for 1/m on a 150-place grid, add the scaled correction and
restore the decade only at projection. The numerator 10^278 fits in
1024 bits and the scaled result in 512 bits.

At e ≤ −150, the scaled correction has magnitude below 10^−150.
Write 1/m = 10^d/c with 0 < c < 10^70 an integer. The distance to
any point on the 72-place grid is zero or at least 1/(c × 10^72),
strictly greater than 10^−142. The reciprocal lies in (0.1, 1].
Every directed rounding boundary and midpoint at up to 70 digits
in that range and its adjacent decades belongs to the grid. The
correction therefore stays in the same open grid cell unless 1/m
lies exactly on a boundary. In that case select the cell immediately
below the signed leading term −1/x. A sticky remainder records the
strict displacement, including just below an overflow threshold.

### Verification

The [generator](../../tools/word_digamma.py) uses monotonicity between
poles with directed MPFR on both sides of each input. For extreme
powers of ten it brackets ψ(1+x) by the values at 0.99 and 1.01 and
rounds each correction plus the exact reciprocal in a single libmpdec
addition. The [tests](../../crates/numkit/tests/word_digamma.rs)
cover all ten rounding modes, exact reciprocal ties, both sides of
poles and zeros, and refusal at severe cancellation.

```sh
python3 -B tools/word_digamma.py | diff - crates/numkit/tests/word_digamma.txt
cargo test --locked -p numkit --no-default-features --test word_digamma --test word_log_gamma
```
