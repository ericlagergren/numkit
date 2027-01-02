# Normalized Fresnel integrals

With `special`, `Context::fresnel_c(x)` and `Context::fresnel_s(x)` take
decimal operands and return `Decimal`. The normalization matters.

| Method | Integral from 0 to x | Leading term at zero |
| --- | --- | --- |
| `fresnel_c` | ∫ cos(πt²/2) dt | x |
| `fresnel_s` | ∫ sin(πt²/2) dt | πx³/6 |

Both functions are odd. They preserve the sign of zero and return
±1/2 at ±∞, subject to the caller's exponent limits. NaNs propagate
and signaling NaNs raise `INVALID_OPERATION`.

## Evaluation and limits

The [series implementation](../../crates/numkit/src/math/fresnel.rs)
supports nonzero finite |x| ≤ 16 and 1 to 512 requested digits. For
other finite nonzero inputs, unlimited precision, or an unresolved
evaluation, it returns quiet NaN and raises `INSUFFICIENT_STORAGE`.
There is no asymptotic expansion for large arguments.

Work with the magnitude u = |x| and z = πu²/2. Integrating the Taylor
terms gives u times a sum of alternating magnitudes
`z^n / (n! (2n+1))`. Start at n = 0 for C or n = 1 for S and advance
by two. Use [bounds on π/2](constants.md) and directed arithmetic,
reversing the endpoint used for each subtracted term. Once
`z² ≤ (n+1)(n+2)`, the magnitudes decrease from index n onward.
The first omitted term then bounds the tail in its own direction.

When `4(adjusted(u)+1) < −(w+8)` at w working digits, the first
correction to either leading term reduces its magnitude by a relative
amount less than u⁴. The correction lies below the working digits.
Keep its direction when rounding each leading bound. Cubing a
normalized mantissa separately from its decimal exponent avoids
underflow of u³ before the final rounding.

For a request of p digits, start at p+48 working digits and double as
needed to handle cancellation, up to 1,024 digits. Each attempt allows
4,096 series steps. Accept only if the endpoints agree on a rounded
representation and flags and the rounded result can be distinguished
from the exact value. Only the selected result affects the caller's
status. These checks have no machine-verified rounding proof.

## Independent checks

The [generator](../../tools/fresnel.py) uses python-flint 0.9.0 to
bound each normalized integral with Arb at 660 decimal digits. Each
[fixture](../../crates/numkit/tests/fresnel.txt) contains an argument
and two adjacent decimal bounds per integral. The
[tests](../../crates/numkit/tests/fresnel.rs) compare 40-digit results
for both functions in all ten modes, plus 512-digit results at x = 16,
tiny corrections, restricted exponents, traps and work limits.

```sh
python3 -B tools/fresnel.py
cargo test --locked -p numkit --features special --test fresnel
```
