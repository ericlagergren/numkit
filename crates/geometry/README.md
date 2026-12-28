# numkit-geometry

Use `orient2d` and `incircle` in the plane and `orient3d` and `insphere`
in space for exact determinant signs on finite binary64 coordinates.
The result describes the input bits, including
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

### Planar predicates

Coordinates are `[x, y]` with y increasing upwards. `Greater` means
counterclockwise for orientation. For a counterclockwise triple it
means inside the circumcircle. Reversing the triple reverses both
signs. `Equal` denotes a zero determinant. A collinear triple defines
no unique circumcircle and can still give a nonzero four-point
determinant. Check orientation first when interpreting circle membership.

### Spatial predicates

Use right-handed coordinates `[x, y, z]`. The sign of `orient3d(a, b, c, d)`
is the sign of the determinant with rows (x, y, z, 1). With normal
(b−a) × (c−a), d on the negative side gives `Greater`, d on the positive
side gives `Less`, and coplanar points give `Equal`.

`insphere(a, b, c, d, e)` uses rows (x, y, z, x²+y²+z², 1).
If the first four points have positive orientation, `Greater` means
e is inside their circumsphere. `Equal` means on the sphere and `Less`
means outside. Swapping two of the first four points reverses both signs.
Four coplanar points define no unique sphere. The determinant can still
be nonzero.

```rust
use core::cmp::Ordering::{Equal, Greater, Less};
use numkit_geometry::{insphere, orient3d};

let a = [1.0, 0.0, 0.0];
let b = [0.0, 1.0, 0.0];
let c = [0.0, 0.0, 1.0];
let d = [0.0; 3];
assert_eq!(orient3d(a, b, c, d)?, Greater);
assert_eq!(insphere(a, b, c, d, [0.5; 3])?, Greater);
assert_eq!(insphere(a, b, c, d, [1.0; 3])?, Equal);
assert_eq!(insphere(a, b, c, d, [1.0, 1.0, 1.0_f64.next_up()])?, Less);
# Ok::<(), numkit_geometry::ConversionError>(())
```

All four predicates accept duplicate points and signed zeros. Any
infinite or NaN coordinate returns `ConversionError::NonFinite`, even
in degenerate cases.

The spatial tests compare both signs with independent unshifted integer
determinants on mixed-exponent inputs. They check near-coplanarity and
one-ulp changes at a sphere boundary across 158 scales.

## Arithmetic

The floating-point paths require ordinary IEEE 754 binary64 operations
with round-to-nearest, ties to even, and gradual underflow. Keep subnormals
enabled. Each path starts from the original inputs and translates the
last point to the origin. For planar orientation, take the cross product of
the two translated vectors. For the circle test, sum the three cyclic
products of a squared length and the cross product of the other two
vectors. These are the determinants with rows (x, y, 1) and
(x, y, x² + y², 1), respectively.

In space, take the scalar triple product of three translated vectors.
For the sphere test, expand along the column of squared lengths, using
the four triple products as minors. On the integer grid scaled by 2¹⁰⁷⁴,
differences use at most 2,099 magnitude bits. Three squares need at most
4,200 bits in sum. A triple product sums six terms of at most 6,297 bits,
so it needs at most 6,300 bits. Summing four products of a squared length
and a triple product needs at most 10,502 bits, excluding temporary
arithmetic storage.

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
   magnitude bits. In the plane, differences take at most 2,099 bits,
   squared lengths and cross products at most 4,199, and the final
   degree-four sum at most 8,400. These bounds describe that determinant,
   excluding temporary arithmetic storage.

## Convex hull

`convex_hull` returns indices into the original input. The first
index wins for duplicate coordinates, including either sign of zero.
The path starts at the lexicographically smallest point (x then y)
and goes counterclockwise without repeating its start.

```rust
use numkit_geometry::{HullPolicy, convex_hull};

let points = [
    [1.0, 0.0], [2.0, 2.0], [0.0, 0.0], [2.0, 0.0],
    [0.0, 2.0], [1.0, 1.0], [-0.0, 0.0],
];
assert_eq!(convex_hull(&points, HullPolicy::Vertices)?, [2, 3, 1, 4]);
assert_eq!(convex_hull(&points, HullPolicy::Boundary)?, [2, 0, 3, 1, 4]);
# Ok::<(), numkit_geometry::ConversionError>(())
```

Empty input gives an empty path. A single distinct point gives just
its index. For collinear input, `Vertices` keeps the two endpoints
and `Boundary` returns all distinct points in increasing order.

Andrew's monotone chain algorithm sorts the indices and scans twice,
once in each direction. Each scan removes clockwise turns, and removes
straight turns for `Vertices`. Exact `orient2d` decisions distinguish a
nearly straight turn from a point on an edge. Each index enters and
leaves a scan at most once, giving O(n) orientation tests in addition
to O(n log n) sort comparisons and O(n) auxiliary indices.

## Delaunay triangulation

`delaunay` returns counterclockwise triangles of original indices.
Each starts at its lexicographically smallest coordinate and the list
is sorted by coordinate triples. The first copy of each coordinate
represents that site. All distinct sites, including those on straight
hull edges, participate unless the entire set is collinear. In that
case, or for fewer than three sites, the list is empty.

```rust
use numkit_geometry::{delaunay, DelaunayError};

let mut sites = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
assert_eq!(delaunay(&sites, 0)?.triangles, [[0, 1, 3], [3, 1, 2]]);

// Move one point a single binary64 step outside the circle.
sites[3][1] = 1.0_f64.next_up();
assert_eq!(delaunay(&sites, 0), Err(DelaunayError::FlipLimit { flips: 0 }));
let mesh = delaunay(&sites, 1)?;
assert_eq!(mesh.flips, 1);
assert_eq!(mesh.triangles, [[0, 1, 2], [0, 2, 3]]);
# Ok::<(), DelaunayError>(())
```

Each successive site in sorted order lies outside the preceding hull.
The initial triangulation joins it to each strictly visible edge. Two
monotone scans enumerate those edges, preserving collinear chains until
an off-line site arrives. This construction needs no extra coordinates.

Lawson flips then process internal edges in lexicographic endpoint order.
A strictly positive `incircle` result requires a diagonal change. An exact
tie keeps the existing diagonal, so rearranging inputs preserves the
geometric triangulation even for cocircular sites. Each change queues
the new diagonal and the affected internal edges again.

To see why this works, lift each site to height x² + y² and interpolate
linearly over each triangle. A strict flip lowers this surface at the
crossing of the diagonals and raises it nowhere. The old edge therefore
cannot reappear. At termination the surface is convex across every
interior edge and hence convex on the hull. Every triangular plane
supports it from below, which is equivalent to an empty open circumdisk.

Inputs are limited to 128 points including duplicates. The requested
budget may be 0 through 8192 flips. Size and budget checks precede
coordinate validation. There are at most 8128 distinct pairs of sites,
so the maximum budget suffices. With n input points and f flips, the
solver uses O(n + f) predicate calls, O((n + f) log n) sorting and
adjacency work, and O(n) storage. An error returns no partial mesh.

## Checks

Run `cargo test --locked -p numkit-geometry`. Unit tests exercise the
three paths individually. Integration tests compare against independent
integer determinants from the raw binary64 encodings without translating
points. They also cover nearly collinear and cocircular triples and
quadruples across 675 scales. Hull tests use an independent gift-wrapping
algorithm with integer determinants and squared distances, including
every subset of a three-by-three grid. Triangulation tests verify the
area, boundary, Euler count and empty circumdisks on the same subsets,
extreme coordinates and a 128-site case requiring 422 flips.
