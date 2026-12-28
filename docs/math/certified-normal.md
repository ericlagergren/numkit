# Certified Decimal standard normal probabilities

These [Context methods](../../crates/numkit/src/math/certified_exp/gaussian/normal.rs)
use `alloc`. Each successful call certifies the representation and flags
for the caller's precision, rounding mode, exponent range and clamp setting.

| Operation | Formula | −∞ | ±0 | +∞ |
| --- | --- | --- | --- | --- |
| `normal_cdf_certified` | Φ(x) = P(Z ≤ x) | 0 | 0.5 | 1 |
| `normal_sf_certified` | P(Z > x) = Φ(−x) | 1 | 0.5 | 0 |
| `normal_pdf_certified` | φ(x) = exp(−x²/2) / √(2π) | 0 | 1/√(2π) | 0 |

The corresponding `_with_limit` methods accept a maximum number of
working decimal places. The default and hard ceiling are **4,096**.
The existing [guarded functions](normal.md) keep their accuracy contract.

## Directed reduction

Set u = |x|/√2 and z = x²/2. The smaller probability equals erfc(u)/2
and the larger equals erfc(−u)/2. Use symmetry to select the sign before
rounding. For example, at eight digits Φ(10) rounds to one while the
direct survival probability rounds to 7.6198530 × 10⁻²⁴.

On a grid with B = 10^w, let k be the integer square root of 2B².
Divide the scaled magnitude interval by [(k/B), (k+1)/B] with lower and
upper quotients rounded outwards. Bound z directly by squaring the
original input interval and halving with a floor and ceiling. This
avoids amplifying the uncertainty in √2 inside exp(−z). Both enclosures
contain the quantities for the same original input.

Use the [certified Gaussian series and continued fraction](certified-erf.md)
with these bounds. The direct tail is selected when the integer lower
bound on z reaches ceil(w/2). Restore the sign of the erfc argument
using directed addition or subtraction. Halve each endpoint exactly by
multiplying its coefficient by five and decrementing its decimal
exponent. Carry that separate exponent through destination rounding.
For the density, apply [integer bounds on 2π](constants.md) and directed
square roots. Multiply the resulting reciprocal interval by directed
bounds on exp(−z). At zero, use z = 0 without expanding the input's
stored exponent.

## Exact values, open intervals and limits

NaNs and infinities bypass the budget. Signaling NaNs raise invalid
operation. Either sign of zero gives the exact probability 0.5 before
context rounding, also independent of the budget. The density at zero
requires refinement. All other finite cases require a finite destination
precision p within budget.

For nonzero x, integrating the density gives 0 < |Φ(x)−0.5| < |x|.
If adjusted(|x|) < −p−2, the result lies strictly within the first
half-step on the known side of 0.5. Even with p = 1 and Emin = 0,
where 0.5 is itself a rounding midpoint, preserving this side gives
the correct result and conditions.

For z ≥ 3(p+2), the smaller probability is strictly between zero and
exp(−z) < 10^(−p−2) by the positive Gaussian tail bound. This determines
the rounded larger probability and its flags. The smaller probability
still uses the direct computation. At |x| ≥ 3 × 10⁹ the density and
smaller probability are below exp(−4.5 × 10¹⁸), strictly inside the
first half-step above zero for every possible destination range.

Other results use the same refinement, work bounds and inexactness
test as the [certified error functions](certified-erf.md). Both endpoint
representations and conditions must agree and the rounded value must
be outside the interval. Exact integer scratch can take three times
the working width plus guards. Long coefficients can require scanning
discarded digits on every retry. On exhaustion return a quiet NaN
and add only `INSUFFICIENT_STORAGE` to the caller's status.

## Independent checks

The [GNU MPFR generator](../../tools/certified_normal.py) uses directed
erfc, square roots, π and exp. libmpdec independently rounds the
bounds in all ten modes. The [integration tests](../../crates/numkit/tests/certified_normal.rs)
include inputs adjacent to decimal rounding boundaries and the series
switch. For large positive x beyond MPFR's default exponent range, one
integration by parts bounds the survival probability between
φ(x)(1−1/x²)/x and φ(x)/x. These agree at the tested destination precision
across the subnormal threshold.

```sh
python3 -B tools/certified_normal.py | cmp - crates/numkit/tests/certified_normal.txt
cargo test --locked -p numkit --features alloc --test certified_normal --test certified_erf
```
