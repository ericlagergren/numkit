# Real Airy functions

With `alloc`, [`Context::airy_ai(x)` and `Context::airy_bi(x)`](../../crates/numkit/src/math/airy.rs)
evaluate the standard real solutions of y′′ = xy. At positive infinity Ai
tends to zero and Bi tends to positive infinity. Both oscillate with
vanishing amplitude toward negative infinity. NaNs follow context rules.

Finite arguments require |x| ≤ 32 and up to 512 requested digits.
Exceeding these limits or failing to resolve a sign or rounding within
the working budget returns a quiet NaN with `INSUFFICIENT_STORAGE`.

## Initial data and series

The value and derivative at the origin determine each solution.

| Solution | Value at zero | Derivative at zero |
| --- | --- | --- |
| Ai | 1 / (3²ᐟ³ Γ(2/3)) | −1 / (3¹ᐟ³ Γ(1/3)) |
| Bi | √3 Ai(0) | −√3 Ai′(0) |

The [generator](../../tools/airy.py) uses Arb to bound all four magnitudes
from these gamma formulas. Each [stored value](../../crates/numkit/src/math/airy_constants.txt)
is the lower of two consecutive decimals at 1,040 fractional places. At
any working precision the implementation rounds this lower bound down.
Its next representable neighbor bounds the exact magnitude from above.

Write t₀ = y(0), t₁ = x y′(0), t₂ = 0. Comparing powers in the differential
equation gives tⱼ = x³ tⱼ₋₃ / (j(j−1)) for j ≥ 3. The two nonzero series
therefore advance in steps of three. The algorithm bounds each magnitude
using directed products and divisions, then applies the signs separately.
Once both ratios are at most one half they stay that small. Twice each
first omitted magnitude bounds the corresponding tail. For tiny nonzero x,
the same geometric bound limits the entire displacement from y(0) to 4|x|.

## Cancellation and verification

At x = 32, Ai is about 10⁻⁵⁴ while the individual series reach about
10⁵¹. Near a zero, even the sign may be uncertain at first. Each attempt
starts with a fresh enclosure at higher precision. The initial 48 guard
digits are included in the working precision, which doubles up to 1,024
digits. Each attempt allows 2,048 paired steps. Both endpoints must round
to the same representation with the same flags, and the rounded value
must lie strictly outside the interval. There is no formal proof of the
implementation's bounds.

The [tests](../../crates/numkit/tests/airy.rs) compare directly to
[Arb Airy intervals](../../crates/numkit/tests/airy.txt), including
consecutive decimals 10⁻¹¹⁰ apart on opposite sides of each first
negative zero. A separate input within 10⁻¹¹⁰⁰ of the first Ai zero
exercises the precision limit.

Regenerate the initial data and test cases using python-flint 0.9.0.

```sh
python3 -B tools/airy.py
cargo test --locked -p numkit --features alloc --test airy
```
