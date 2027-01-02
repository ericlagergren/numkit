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

The [implementation](../../crates/numkit/src/math/fresnel.rs) chooses
between Taylor series and a certified [oscillatory tail](oscillatory-tails.md).
An exact context, exhausted allocation or an unresolved evaluation at the
largest working precision raises `INSUFFICIENT_STORAGE` and returns a
quiet NaN.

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

For a request of p digits, start at p+48 working digits. The Taylor
path reserves an additional ceil(u²) places for cancellation because
exp(πu²/2) < 10^(u²). When a lower square enclosure reaches 12 times
the working precision, use the oscillatory tail. Double the working
precision when the enclosure fails to decide the rounding or the
result's exactness. Only the final flags reach the caller.

## Independent checks

The [generator](../../tools/fresnel.py) uses python-flint 0.9.0 to
bound each normalized integral with Arb at 1,050 decimal digits. Each
[fixture](../../crates/numkit/tests/fresnel.txt) contains an argument
and two adjacent decimal bounds per integral. The
[tests](../../crates/numkit/tests/fresnel.rs) compare 40-digit results
for both functions in all ten modes, 730-digit results on both sides of
the Taylor and oscillatory dispatch, tiny corrections, sparse phase
axes, restricted exponents and traps.

```sh
python3 -B tools/fresnel.py
cargo test --locked -p numkit --features special --test fresnel
```
