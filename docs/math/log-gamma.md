# Signed log-gamma

With `alloc`, [`Context::log_gamma`](../../crates/numkit/src/math/gamma/log_gamma.rs)
returns `(ln|Γ(x)|, sign Γ(x))` for a decimal operand. The second component
is an `i8`. The signs of the two components have distinct meanings.
For example, Γ(−½) is negative and its magnitude exceeds one, so the
pair at ten significant digits is `(1.265512123, -1)`.

| Input | Logarithm | Sign | Additional conditions |
| --- | --- | --- | --- |
| 1 or 2 | Exact +0 | +1 | Context clamp applies |
| +0 or −0 | +∞ | +1 or −1 respectively | `DIVISION_BY_ZERO` |
| +∞ | +∞ | +1 | None |
| Negative integer or −∞ | Quiet NaN | 0 | `INVALID_OPERATION` |
| NaN | Propagated quiet NaN | 0 | `INVALID_OPERATION` for signaling NaN |
| Unresolved evaluation | Quiet NaN | 0 | `INSUFFICIENT_STORAGE` |

The method uses the context rounding mode and exponent limits. Other
finite evaluations raise `INEXACT | ROUNDED` and the usual range flags of
the logarithm. Overflow or underflow of the logarithm preserves the sign
of gamma. Intermediate calculations keep their flags private.

## Evaluation

See [directed Stirling bounds](gamma.md) for the shared coefficient
recurrence, reflection, pole treatment and final rounding test.

## Independent checks

The [generator](../../tools/log_gamma.py) verifies exact dyadic inputs
at 4096 bits, evaluates MPFR's `mpfr_lgamma` in both directions at
1024 bits, and converts each endpoint outward. Both gamma signs must
match. Python's libmpdec checks the rounded endpoints against the
stored reference at 7, 34 and 100 digits in all ten modes.

The [tests](../../crates/numkit/tests/log_gamma.rs) include both sides
of poles, two arguments bracketing a reflected zero of the logarithm,
large positive and negative magnitudes, remote decimal digits,
context traps and work exhaustion.

```sh
python3 -B tools/log_gamma.py | diff - crates/numkit/tests/log_gamma.txt
cargo test --locked --features alloc --test log_gamma --test gamma
```

## Directed logarithms on BID and DPD words

All ten formats provide const `log_gamma()` (ties to even) and
`log_gamma_round(mode)`. The latter returns `((log, sign), flags)`.
The gamma sign and the logarithm's sign are independent. For example,
Γ(−1/2) is negative and has positive log magnitude, while Γ(−5/2)
is negative and has negative log magnitude. Generic callers can use
`DecimalInterchange::log_gamma_round`. `InterchangeContext::log_gamma`
returns the pair and records its status.

Signed zeros give (+∞, ±1) with division by zero. Negative integers
and −∞ signal invalid operation. Positive infinity gives (+∞, 1).
At one and two the answer is (+0, 1). Every NaN result has sign code
zero, including a quiet NaN with `INSUFFICIENT_STORAGE` when the
[bounded kernel](../../crates/numkit/src/interchange/transcendental/gamma.rs)
cannot prove a rounding.

### Enclosures and size limits

Use directed arithmetic at 128 decimal places. Let a = |x|. For a < 256
start at 1 + a and shift up by integers until z ≥ 256. Accumulate the
product P of the factors passed along the way. Then ln Γ(1+a) =
ln Γ(z) − ln P. There are at most 255 factors. Divide the mantissa
of P by 10^8 each time the lower bound reaches that value, tracking
the removed decades. Each normalization leaves the mantissa at least
one. The factor is below 257, so before normalization the mantissa is
below 10^11 including outward rounding. The product and z can both be
normalized for the directed logarithm.

Use Stirling's formula at z with the
[first 29 corrections](../../crates/numkit/src/elementary/stirling.rs).
For positive real z the remainder has the sign of the first omitted
term and magnitude bounded by that term
([DLMF 5.11(ii)](https://dlmf.nist.gov/5.11#ii)). Term 30 is negative,
with magnitude at most |B₆₀| / (60 × 59 × 256^59) < 10^−111. Evaluate
the alternating corrections by Horner's rule in 1/z². The terms
decrease throughout this truncation, so every inner difference of
magnitudes is nonnegative. Even the largest coefficient is below
10^30. The products before rescaling fit in 1024 bits.

For a ≥ 256 write a = m × 10^e with 1 ≤ m < 10. Evaluate the formula
divided by 10^e using t = 10^−e and 1/a = t/m. For ln Γ(a) the leading
terms are (m − t/2) ln a − m. For ln Γ(1+a) use (m + t/2) ln a − m.
Keep the true scale separate until destination rounding. No integer
needs a length proportional to the input exponent.

For negative nonintegers, let f be the distance to the nearest integer.
The sign is negative exactly when floor(a) is even. Reflection gives

    ln |Γ(−a)| = −ln f − ln(sin(πf)/(πf)) − ln Γ(1+a).

For a ≥ 0.1 the fractional part fits in 70 places, so the reduction
is exact. For smaller a use f = a and evaluate ln f from its original
significand and exponent. Enclose the normalized sine by its alternating
series through term 64. Successive ratios are at most π²/24, so the last
two partial sums bracket the result. Intersect its upper bound with one
before taking the logarithm of the reciprocal.

### Near one and two

For k = 1 or 2 and 0 < |h| ≤ 10^−30, put δ = k − 1. Expand

    ln Γ(k+h)/h = δ − γ + (ζ(2) − δ)h/2 − (ζ(3) − δ)h²/3 + R.

This follows from the [log-gamma expansion](https://dlmf.nist.gov/5.7#E3)
and the recurrence at two. Since ζ(n) < 2 for n ≥ 2, the remainder
obeys |R| ≤ 2|h|³/(1−|h|) < 10^−89. Restore the normalized displacement
only after enclosing the quotient. This preserves precision at the
immediate decimal256 neighbors of one and two.

### Verification and limits

Before reporting inexactness require a fixed sign for the logarithm,
a strictly inexact lower magnitude bound and equal truncations of
both endpoints. The requested rounding and range conditions must also
agree. Severe cancellation elsewhere can remain unresolved, for example
near a negative root of ln |Γ(x)|. [Tests](../../crates/numkit/tests/word_log_gamma.rs)
check one such refusal and both signs near poles.

The [generator](../../tools/word_log_gamma.py) verifies the Stirling
coefficients as exact rationals and the Euler and Apéry constants with
directed MPFR bounds. For each [reference](../../crates/numkit/tests/word_log_gamma.txt)
it uses monotonicity of digamma between poles to determine which input
endpoint minimizes the logarithm. It requires equality of both gamma
signs and both libmpdec projections in every rounding mode.

```sh
python3 -B tools/constants.py
python3 -B tools/word_log_gamma.py | diff - crates/numkit/tests/word_log_gamma.txt
cargo test --locked -p numkit --no-default-features --test word_log_gamma
```
