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

## Negative zeros

[`Context::airy_ai_zero(k)` and `Context::airy_bi_zero(k)`](../../crates/numkit/src/math/airy/roots.rs)
return negative zeros in descending order. The first is the one closest
to zero. At ten digits with ties to even these first zeros round to
−2.338107410 and −1.173713223 respectively. The index runs from 1
through 38 for Ai and 1 through 39 for Bi. The requested precision
runs from 1 through 34 digits. Index zero signals `INVALID_OPERATION`.
Excess work, unsupported precision and unresolved signs or rounding
give quiet NaN with `INSUFFICIENT_STORAGE`.

### Separation and enumeration

For t = −x the equation becomes y″ + t y = 0. The initial values of
both functions are positive. A zero with zero derivative would force
the solution to vanish identically by uniqueness. All zeros in the
search are simple. Between any two zeros a < b in [0,32], integration
by parts and the Dirichlet Poincaré inequality give

```text
(π/(b−a))² ∫ y² ≤ ∫ (y′)² = ∫ t y² ≤ 32 ∫ y².
```

Thus b−a ≥ π/√32 > 1/2. Scan the 65 points x = 0, −1/2, …, −32.
An unambiguous sign at each end of a cell determines its root count.
Opposite signs imply one zero and equal signs exclude a zero. The full
scan finds 38 zeros of Ai and 39 of Bi. The signs at both ends
of the scan are strict. The next negative zero of either function
lies beyond the scalar series domain. Requests for those later roots
signal `INSUFFICIENT_STORAGE`.

### Signed refinement

Enclose each signed value with the [two directed series](#initial-data-and-series).
Grid signs start at 40 digits. A strict sign requires both bounds to be
positive or both negative. On reaching the kth sign change, put the
negative endpoints in increasing order and refine directly on that
interval. This applies the chosen rounding direction to a negative
root, including when the result overflows.

The [shared search](../../crates/numkit/src/math/zeros.rs) uses the
same [refinement and rounding test](bessel.md#refinement-and-rounding)
as Bessel J zeros. Allow 176 probes, the first 16 with optional
secant proposals. Use 12 guard digits for the coordinates. Refinement
signs start with 52 guard digits, with ambiguous signs retried at
doubled precision up to 192 digits. Every attempt retains the Airy
limit of 2,048 paired series steps. Accept only matching rounded
bracket endpoints with matching inexact flags and a rounded value
outside the open bracket.

The [generator](../../tools/airy_zeros.py) uses python-flint 0.9 to
compare an independent Arb zero enclosure with a half-step sign scan
and direct signs at each stored endpoint. The [77 brackets](../../crates/numkit/tests/airy_zeros.txt)
are each 10⁻⁶⁰ wide. The [tests](../../crates/numkit/tests/airy_zeros.rs)
check every supported index and exercise all ten modes near a midpoint
and a representable grid value.

```sh
python3 -B tools/airy_zeros.py | diff -u crates/numkit/tests/airy_zeros.txt -
cargo test --locked -p numkit --features alloc --test airy_zeros --test bessel_j_zeros
cargo test --locked -p numkit --features alloc --lib full_sign_grid
```
