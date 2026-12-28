# Principal inverse sines and cosines of complex decimals

The [context methods](../../crates/numkit/src/pairs/decimal/functions/inverse/sine.rs)
take finite decimal components. Angles are in radians. A signed zero on
a cut selects the limiting value from that side.

| Function | Cut | Sign on the cut |
| --- | --- | --- |
| `asin_with` | Real axis beyond ±1 | Imaginary sign follows the input |
| `acos_with` | Real axis beyond ±1 | Imaginary sign reverses |
| `asinh_with` | Imaginary axis beyond ±i | Real sign follows the input |
| `acosh_with` | Real axis below 1 | Imaginary sign follows the input |

## Distances from the branch points

For z = x + iy set a = |x|. Let r and s be the distances from a + iy
to −1 and +1 and let α = (r + s)/2. The two nonnegative quantities
u = √(α² − a²) and b = acosh(α) determine all components.

- asin(z) has real part atan2(x, u) and imaginary part ±b.
- acos(z) has real part atan2(u, x) and imaginary part ∓b.
- acosh(z) has real part b and imaginary part atan2(±u, x).
- For asinh(z), swap the input coordinates, apply asin and swap back.

The upper signs apply when the imaginary input has a positive sign.
These identities follow by writing the real and imaginary parts of
sin(v + iw) and using α = cosh(w).

Near the real axis, subtracting a or 1 from α can lose a small component.
Instead use d = √(α − max(a, 1)). Rationalizing each distance gives

    d = hypot(y / √(2(r + a + 1)), y / √(2(s + |a − 1|))).

The two factors √(α − a) and √(α − 1) equal d and hypot(d, √|a − 1|)
in the order determined by a. Multiply by √(α + a) and √(α + 1),
respectively, to obtain u and sinh(b). Real-axis cases are handled
separately, including a = 1 where a denominator would vanish.

When a coordinate exceeds the working digit count by more than three
decades in adjusted exponent, use u ≈ |y| and b ≈ ln|z| + ln(2).
The [inverse tangent](complex-inverse-tangents.md) working precision
and staged rounding limits apply. Small corrections can affect the
last digit, especially under directed rounding.

## Independent checks

The [reference generator](../../tools/complex_decimal_sines.mjs) uses
integer fixed-point arithmetic. Direct distances at 830 decimal places
must agree with a second formula at 980 places using the real and
imaginary parts of √(1−z²). The generator preserves the side of shorter
rounding boundaries in the 100-digit output. The [tests](../../crates/numkit/tests/complex_decimal_sines.rs)
include signed axes, points on both sides of the cuts, perturbations as
small as 10⁻¹²⁰ and large arguments.

```sh
node tools/complex_decimal_sines.mjs | diff -u crates/numkit/tests/complex_decimal_sines.txt -
cargo test --locked --features alloc --test complex_decimal_sines
```
