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

## Recurrence and reflection

The [shared gamma kernel](../../crates/numkit/src/math/gamma.rs) computes
`g = ln Γ(1 + |x|)`. It raises the argument by integer steps and keeps
the recurrence product as a scaled coefficient and a power of ten.
Once the argument reaches the working precision in decimal places,
Stirling's series supplies the logarithm. Subtracting the log of the
product undoes the recurrence. This avoids forming Γ(x), which can
overflow while the logarithm is still small.

For positive x the result is `g − ln x` with positive gamma sign.
For negative nonintegral x, reflection gives

```
ln|Γ(x)| = ln π − ln|sin(πx)| − g
sign Γ(x) = sign sin(πx)
```

The [half-turn reduction](../../crates/numkit/src/math/extended.rs)
keeps the distance to an integer before multiplying by π. This preserves
the side of the pole and the size of its logarithmic contribution even
when the first nonzero fractional digit lies far beyond the output precision.

## Accuracy and limits

This is a guarded approximation. Close rounding boundaries can still
give a wrong last digit. The method supplies no certified enclosure.

* For requested precision p, try `p + 48`, `2p + 96`, then `3p + 640`
  decimal places. At each precision n, require at least `p + 24` digits
  after cancellation. Keep at most `n − 12` significant digits before
  checking the [guard digits](../../crates/numkit/src/math/mod.rs).
  Retry when the approximation approaches a representable value or
  midpoint. Stop with `INSUFFICIENT_STORAGE` if no attempt succeeds.
* For an adjusted exponent at most −n, use `−ln|x|`. The omitted
  correction is O(x). For an adjusted exponent at least n, retain the
  exponent separately and use `x (ln|x| − 1)`. The remaining Stirling
  terms grow at most logarithmically. For a negative noninteger of this
  size, the distance to a pole is at least `10^(-MAX_PRECISION)`, so
  the magnitude of the extra log-sine term is at most
  `MAX_PRECISION × ln 10`. The parity of the integer part of the
  magnitude determines the sign of gamma.
* Near k = 1 or 2, `ln Γ(k + d)` has a simple zero at d = 0. If d
  is too small, shift it by a power of ten to a displacement h with
  adjusted exponent `−floor(n/2)`. Evaluate `ln Γ(1 + h)`, adding h
  for k = 2 since `ln(1 + h) = h + O(h²)`. Undoing the shift keeps
  the linear term and introduces a relative error of order |h|.
* Special cases precede the work checks. Other inputs require a finite
  precision of at most 4096. The Stirling coefficient workspace grows
  quadratically in the working precision. The reflected sine, when
  needed, accepts at most 99,900 input coefficient digits. Exceeding
  either limit gives `INSUFFICIENT_STORAGE`.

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
