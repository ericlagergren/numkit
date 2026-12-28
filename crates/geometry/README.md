# numkit-geometry

Use `orient2d` and `incircle` for exact determinant signs on finite
binary64 coordinates. The result describes the input bits, including
subnormals. Coordinates rounded before the call may already have lost
information. This opt-in `no_std` crate uses numkit with `alloc` for the
exact fallback. The default numkit build is unchanged.

```rust
use core::cmp::Ordering::{Equal, Greater, Less};
use numkit_geometry::{incircle, orient2d};

let a = [1.0, 0.0];
let b = [0.0, 1.0];
let c = [-1.0, 0.0];
assert_eq!(orient2d(a, b, c)?, Greater);
assert_eq!(incircle(a, b, c, [0.0, 0.0])?, Greater);
assert_eq!(incircle(a, b, c, [0.0, -1.0])?, Equal);
assert_eq!(incircle(a, b, c, [0.0, -1.0 - f64::EPSILON])?, Less);

// Both products round to 1. Their exact difference is −ε².
let e = f64::EPSILON;
assert_eq!(orient2d([1.0 + e, 1.0], [1.0, 1.0 - e], [0.0, 0.0])?, Less);
# Ok::<(), numkit_geometry::ConversionError>(())
```

## Signs and inputs

Coordinates are `[x, y]` with y increasing upwards. `Greater` means
counterclockwise for orientation. For a counterclockwise triple it
means inside the circumcircle. Reversing the triple reverses both
signs. `Equal` denotes a zero determinant. A collinear triple defines
no unique circumcircle and can still give a nonzero four-point
determinant. Check orientation first when interpreting circle membership.
Duplicate points and signed zeros are valid. Any infinite or NaN
coordinate returns `ConversionError::NonFinite`, even in degenerate cases.

## Arithmetic

The floating-point paths require ordinary IEEE 754 binary64 operations
with round-to-nearest, ties to even, and gradual underflow. Keep subnormals
enabled. Each path starts from the original inputs and translates the
last point to the origin. For orientation, take the cross product of
the two translated vectors. For the circle test, sum the three cyclic
products of a squared length and the cross product of the other two
vectors. These are the determinants with rows (x, y, 1) and
(x, y, x² + y², 1), respectively.

1. The filter brackets every operation with adjacent floats. Products
   take the extreme corner values. A finite interval strictly above or
   below zero proves the sign. A nonfinite bound or possible zero
   requires a new calculation.
2. Checked `numkit::QuadDouble` expansions keep every bit of each
   operation or signal failure. A successful result's leading component
   has the exact sign. It is the nearest float to a sum of multiples of
   2⁻¹⁰⁷⁴ and can round to zero only for an exact zero.
3. Overflow, bits below the subnormal grid or insufficient expansion
   capacity trigger exact `numkit::Rational` arithmetic. This path may
   allocate. Scaling all inputs by 2¹⁰⁷⁴ gives integers of at most 2,098
   magnitude bits. Differences take at most 2,099 bits, squared lengths
   and cross products at most 4,199, and the final degree-four sum at
   most 8,400. These bounds describe the determinant on that grid,
   excluding temporary arithmetic storage.

## Checks

Run `cargo test --locked -p numkit-geometry`. Unit tests exercise the
three paths individually. Integration tests compare against independent
integer determinants from the raw binary64 encodings without translating
points. They also cover nearly collinear and cocircular triples and
quadruples across 675 scales.
