# Real digamma

[`Context::digamma`](../../crates/numkit/src/math/gamma/digamma.rs) computes
ψ(x) = Γ′(x)/Γ(x) for real decimal operands under `alloc`. Negative
integers and negative infinity are invalid. At ±0 the result is ∓∞
with division by zero. Positive infinity maps to itself. NaNs follow
the context's propagation rule.

For higher derivatives at positive arguments, see
[trigamma and polygamma](polygamma.md).

## Evaluation

For t = |x|, first compute ψ(1+t). Shift the argument to z at least as
large as the working precision in decimal places, accumulating the
recurrence ψ(u) = ψ(u+1) − 1/u. At z use

    ψ(z) ≈ ln(z) − 1/(2z) − Σ B₂ₖ/(2k z^(2k)).

This uses the [log-gamma](log-gamma.md) Bernoulli recurrence. The
normalized weight starts at 1/(2πz)² and its ratio is
2k(2k+1)/(2πz)². Stop at the working precision or when the next weight
vanishes on the fixed-point grid. For t at least 10 to the power of
the working precision, use ln(t) directly, since the correction is O(1/t).

Subtract 1/x for positive x. For negative nonintegers subtract
π cot(πx) using decimal half-turn reduction before multiplication by π.
An exact reciprocal close to a pole requires care. When x = −k+d and
d is tiny, the next term after −1/d is Hₖ − γ. This is negative at k = 0
and positive for k ≥ 1. Preserve that direction when the entire
correction fits below the reciprocal's least significant digit.

## Accuracy and limits

The result uses the caller's rounding mode and guarded approximations.
There is no universal correct-rounding guarantee. Nontrivial results
raise `INEXACT` and `ROUNDED`. For p requested digits, try p+48,
2p+96 and 3p+640 places. Check cancellation and proximity to rounding
boundaries before accepting a result. The Bernoulli workspace grows
quadratically in the number of places. Exact contexts, exhausted work budgets (default p up to 4096),
exhausted half-turn reduction or unresolved cancellation return a quiet
NaN and `INSUFFICIENT_STORAGE`. The near-pole shortcut reserves 100 places from the work budget.

[The tests](../../crates/numkit/tests/digamma.rs) compare 24 inputs at
7, 34 and 100 digits under ten rounding modes. The dyadic cases include
both sides of positive and negative zeros of ψ, near-pole values,
and large arguments. Directed MPFR bounds must agree with the compact
decimal reference after rounding. Regenerate with MPFR 4.2.

```sh
python3 -B tools/digamma.py > crates/numkit/tests/digamma.txt
cargo test --locked --features alloc --test digamma --test gamma --test log_gamma
```
