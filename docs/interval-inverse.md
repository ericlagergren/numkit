# Inverse trigonometric and hyperbolic intervals

The [interval methods](../crates/numkit/src/interval/inverse.rs) use
finite BID or DPD endpoints of any supported width. Angles are in radians.
Each operation requires the entire input to lie in the function's
domain and returns `ConversionError::Invalid` for a domain violation.

| Method | Domain | Where to evaluate the lower and upper bounds |
| --- | --- | --- |
| `try_asin` | [−1, 1] | Left, then right |
| `try_acos` | [−1, 1] | Right, then left |
| `try_atan` | All finite inputs | Left, then right |
| `try_sinh`, `try_tanh`, `try_asinh` | All finite inputs | Left, then right |
| `try_cosh` | All finite inputs | Least magnitude, then greatest magnitude |
| `try_acosh` | [1, +∞) | Left, then right |
| `try_atanh` | (−1, 1) | Left, then right |

The listed functions increase throughout their domains except for
inverse cosine, which decreases, and hyperbolic cosine, which is even
and increases on the nonnegative half-line. Taking the absolute value
of the input interval therefore captures the minimum of hyperbolic
cosine at zero, including when both endpoints are far from zero.

## Polar angles

`y.try_atan2(x)` encloses the principal angles of all pairs in the
rectangle. A rectangle containing the origin fails the domain check.
On a continuous branch, the angle increases or decreases along each
horizontal or vertical line. The signs of the partial derivatives are
those of `−y` and `x`, respectively. Evaluating the four corners in each
rounding direction gives the bounds, including when an edge is an axis.

On the negative x-axis, positive zero in `y` selects +π and negative
zero selects −π. A rectangle crossing this cut needs both limiting
angles even when none of its corners lie on the cut. The method returns
the outward hull of [−π, π] if `x` is strictly negative and the signs
of the `y` endpoints differ. This includes a rectangle with `y = [−0, 1]`.
For `y = [+0, 1]`, all angles instead lie in the upper half-plane.
On the positive x-axis the interval [−0, +0] keeps both signs.

## Rounding and verification

Each bound uses the [directed word kernels](../crates/numkit/src/interchange/transcendental.rs).
The lower endpoint rounds toward negative infinity and the upper toward
positive infinity. Directed underflow remains valid. Overflow, including
finite saturation, and an unresolved rounding return
`ConversionError::Range`. All methods use fixed storage.

The [reference generator](../tools/interval_inverse.py) samples dyadic
points with 1024-bit MPFR. The grid includes endpoints, interior points,
zero extrema and both sides of a crossed cut. Both MPFR directions must
agree after rounding to the destination in the required direction.
The [tests](../crates/numkit/tests/interval_inverse.rs) check both bounds
in all ten word formats. Separate cases exercise domain limits, points
adjacent to poles, signed zeros, subnormal inputs and overflow.

```sh
python3 -B tools/interval_inverse.py | diff - crates/numkit/tests/interval_inverse.txt
cargo test --locked --test interval_inverse
cargo run --locked --manifest-path tools/noalloc/Cargo.toml --features count
```
