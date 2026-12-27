# Shifted logarithms, exponentials and log-sum-exp

The [allocation-backed Context methods](../../crates/numkit/src/math/extended/stable.rs)
accept decimal operands and return a `Decimal` using the caller's rounding
mode and exponent bounds.

| Method | Real value | Exact and exceptional cases |
| --- | --- | --- |
| `log2p1(x)` | log₂(1 + x) | Integer logarithms of powers of two |
| `log10p1(x)` | log₁₀(1 + x) | Integer logarithms of powers of ten |
| `exp2m1(x)` | 2^x − 1 | Exact coefficients for small integer exponents |
| `exp10(x)` | 10^x | Integer exponents shift the decimal point |
| `exp10m1(x)` | 10^x − 1 | Integer exponents use a decimal shift followed by subtraction |
| `logaddexp(x, y)` | ln(exp(x) + exp(y)) | Negative infinity is an identity, positive infinity dominates |

NaNs propagate first, with signaling NaNs quieted and `INVALID_OPERATION`
raised. The shifted logarithms give negative infinity and
`DIVISION_BY_ZERO` at −1 and signal `INVALID_OPERATION` below −1.
All unary methods map positive infinity to positive infinity. At negative
infinity `exp10` gives positive zero and the shifted exponentials give −1.
The four shifted functions preserve both signs of zero.

The [real polylogarithms](polylog.md) include Li₁(x) = −ln(1−x)
for x < 1, with their own series and work limits.

## Accuracy and resource limits

Exact cases round in the destination context, including its exponent
clamp. Other finite results use guarded approximations with `INEXACT`
and `ROUNDED`. Range flags follow the final result. Internal contexts
keep speculative conditions local. The guarded methods have no universal
correct-rounding guarantee. Inputs very close to a rounding boundary may
still select the adjacent value. The [certified exponential](certified-exp.md)
covers one step of log-sum-exp, with subsequent steps subject to the
guarded contract.

A workspace has at most 100,000 fractional decimal places, including
guard digits. Large input coefficients and exact arithmetic can use
additional storage. Unsupported exact-context computations and exhausted
workspaces signal `INSUFFICIENT_STORAGE` and return a quiet NaN.

### One-argument functions

The ordinary evaluation has 32 extra places plus an allowance for
cancellation or multiplication by a large exponent. The shared
[working kernels](../../crates/numkit/src/math/work.rs) evaluate the
logarithm as a mantissa contribution plus a multiple of ln(10), and the
exponential with its decimal exponent kept separate. A guard-digit test
can request a second evaluation with more places.

- Near −1, form 1 + x in an exact context before taking a logarithm.
  If the stored exponent exceeds 100,000, omitting the one changes
  ln(x) by less than 1/x. Handle a large exact power of ten separately
  so that `log10p1` approaches its integer answer from above.
- For |x| below 10^(−p−32), where p is the target precision, scale
  the mantissa by 1/ln(b) or ln(b) and restore the original exponent.
  The relative corrections in ln(1+x)/x and (exp(t)−1)/t, t = x ln(b),
  are O(|x|). This retains significant digits even when the input
  exponent is far outside the workspace. The irrational factor can
  leave the linear term closer to a rounding boundary than one input
  quantum. Unless the quadratic term lies at least 32 places below that
  quantum, evaluate the full shifted function when cancellation fits
  the workspace, so a retry retains the term. For `exp10` keep the side
  of one indicated by the sign of x.
- For a large negative exponent the shifted exponential approaches −1
  from above. When this gap is below the guard digits a positive tail
  keeps the correct side for directed rounding. At magnitude 10¹⁹ or
  above, 2^|x| and 10^|x| exceed every supported destination range.
- For binary integer exponents up to 4(p+8) in magnitude, use 2^n or
  5^n × 10^(−n) before subtraction. The coefficient construction is
  limited to n ≤ 100,000. Larger positive powers beyond 4(p+8) have
  more digits than the requested precision. In exact contexts the
  base-ten subtraction also has a 100,000-place limit.

### Two-argument function

Let a be the larger operand and b the smaller. Adding the positive
correction ln(1 + exp(b−a)) to a avoids forming either large exponential.
If the gap has magnitude at least 10¹⁹, the correction lies below every
input and output quantum. Keep its positive sign, including when a is
zero and the result underflows.

Otherwise start at p + 48 working digits. Compute exp(b−a) with
`exp_certified` in a private context. For a subnormal intermediate,
recompute with the decimal exponent stored separately. When the
exponential is below the working places, use it as the leading term of
the correction. Else increase the logarithm's working precision by the
number of places lost when adding one.

Apply a relative guard margin of roughly 10^(24−w) at working precision
w. This reserves room for up to 19 integer digits in the gap and for
evaluation error. Round the sums with the smaller and larger correction
independently in copies of the destination context. Require agreement on
representation and flags, including inexactness. On disagreement, double
the working precision and recompute from the original operands. This
retry matters when a is negative and almost cancels the correction.

## Independent checks

[The generator](../../tools/stable_logs.py) uses the five dedicated
MPFR 4.2 unary operations. For log-sum-exp it evaluates the direct
expression with 2,048-bit intermediate exponentials and a directed
logarithm. Both bounds must agree after libmpdec rounding, including
status. [The tests](../../crates/numkit/tests/stable_logs.rs) cover all
ten modes, near cancellation, extreme exponents, domain errors, traps,
exact powers, exhaustion and directed tails.

Regenerate on GNU/Linux with `libmpfr.so.6` installed.

```sh
python3 -B tools/stable_logs.py > crates/numkit/tests/stable_logs.txt
cargo test --locked --features alloc --test stable_logs
```
