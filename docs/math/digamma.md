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
