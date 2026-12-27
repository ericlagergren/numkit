# numkit-arrays

This standalone crate adds checked arithmetic to ndarray 0.17.2 and
nalgebra 0.35.0. Use a path dependency on `integrations/arrays`, enable the
`ndarray` or `nalgebra` feature (or both) and import `CheckedArray`. The
adapter uses numkit's `alloc` feature. Neither array library is enabled
by default.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr1;
use numkit::{Fixed32, Rounding};
use numkit_arrays::CheckedArray;

type T = Fixed32<1>;
let a = arr1(&[T::from_raw(5); 2]);
let b = arr1(&[T::from_raw(1); 2]);
// Each product is 0.05. Half-even rounds each separately to 0.0.
assert_eq!(a.checked_mul(&b)?, arr1(&[T::ZERO; 2]));
// Summing first retains the exact 0.1.
let dot = a.exact_dot(&b)?;
assert_eq!(dot.finish_round::<1>(Rounding::HalfEven)?, T::from_raw(1));
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

```rust
# #[cfg(feature = "nalgebra")] {
use nalgebra::{DVector, Vector2};
use numkit::{Rational, Rational32};
use numkit_arrays::CheckedArray;

let h = Rational32::new(1, 2)?;
let a = Vector2::new(h, h);
let b = DVector::from_element(2, Rational32::ONE);
let sums = a.checked_zip(&b, |x, y| x.checked_add(*y))?;
assert_eq!(sums[0], Rational32::new(3, 2)?);
assert_eq!(a.exact_dot(&b)?.into_inner(), Rational::ONE);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Shape and scalar rules

`CheckedArray` requires identical input dimensions. Owned inputs and views can
have different strides. There is no implicit broadcasting or flattening.
`checked_add`, `checked_sub`, `checked_mul` and `checked_div` apply numkit's
`DecimalArithmetic` elementwise, including scalar rounding and IEEE special
values. Use `checked_zip` for rational arithmetic and custom checks.
The result is an owned ndarray with the left operand's dimension type
or a nalgebra `DMatrix` with the same row and column counts.

Shape errors carry both shapes and precede scalar checks. An arithmetic
error gives the first failing zero-based offset in logical iteration
order, row-major for ndarray and column-major for nalgebra. No partial
array or accumulator escapes.

## Exact rational linear systems

Import `ExactDeterminant` and `ExactSolve` for square matrices of
arbitrary-precision `Rational`. Both methods borrow their inputs and
respect strides. For ndarray, use a two-dimensional matrix and a
one-dimensional right-hand side to get an `Array1<Rational>`. For nalgebra,
use a static or dynamic matrix and a column vector to get a
`DVector<Rational>`.

```rust
# #[cfg(feature = "nalgebra")] {
use nalgebra::{Matrix2, Vector2};
use numkit::Rational;
use numkit_arrays::{ExactDeterminant, ExactSolve};

// Solve 2x + y = 1 and x - y = 0.
let a = Matrix2::new(2, 1, 1, -1).map(Rational::from_integer);
let b = Vector2::new(Rational::ONE, Rational::ZERO);
assert_eq!(a.exact_determinant()?, Rational::from_integer(-3));
let third = Rational::new(1, 3)?;
assert_eq!(a.exact_solve(&b)?, Vector2::new(third.clone(), third));
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Both methods check dimensions before copying the matrix. A 0 × 0 matrix
has determinant one and an empty solution for an empty right-hand side.
A singular matrix has determinant zero. Solving it returns
`SolveError::Singular` for both inconsistent and underdetermined systems.

Gaussian elimination uses the first nonzero pivot in each column. Row
swaps change the determinant sign and move the right-hand side with its
equation. Back substitution uses exact rational division. Each call takes
O(n³) rational operations and O(n²) rational entries of working storage.
Intermediate numerators and denominators can grow substantially, so the
time and memory per entry depend on the input.

## Verified interval linear systems

Use `VerifiedSolve` with the same shapes as `ExactSolve` and entries of
type `Interval<Decimal>`. Each matrix and right-hand side entry may vary
independently. A certificate encloses the unique solution of **every**
admissible system in one vector of intervals. This includes uncertainty
in the coefficients as well as outward rounding of the final endpoints.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::{arr1, arr2};
use numkit::{Decimal, Interval, Rational};
use numkit_arrays::{Verification, VerifiedSolve};

let a = arr2(&[[Interval::new(Decimal::from(3), Decimal::from(5))?]]);
let b = arr1(&[Interval::singleton(Decimal::from(1))?]);
let Verification::Certified { bounds, defect, radius } = a.verified_solve(&b, 4)? else {
    panic!("the coefficient stays strictly positive");
};
assert_eq!(defect, Rational::new(1, 4)?);
assert_eq!(radius, Rational::new(1, 12)?);
assert_eq!(bounds[0].to_string(), "[0.1666, 0.3334]");
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Write the input as `A = M ± Δ` and `b = c ± δ`, using exact rational
midpoints and radii. Gaussian elimination on the augmented matrix
`[M | I]` gives `R = M⁻¹`. A missing pivot returns
`Verification::SingularMidpoint` because the family contains at least
one singular matrix.

For any admissible A and b, consider the map `T(y) = y + R(b − Ay)`.
Its fixed points solve the system since R is invertible. The entrywise
bound `|I − RA| = |R(M − A)| ≤ |R|Δ` bounds the absolute row sums by
the vector `g = |R|Δ1`, where 1 is a column of ones. If
`q = max(g) < 1`, T is a contraction in the infinity norm. It has a
unique fixed point y, so A is nonsingular. If q is at least one, the
result is `Verification::Unresolved`. This sufficient test can fail
even for a family of invertible matrices.

At `x = Rc`, the residual satisfies `|T(x) − x| ≤ z = |R|(δ + Δ|x|)`.
The triangle inequality gives `‖y − x‖∞ ≤ q ‖y − x‖∞ + max(z)`, hence
`ρ = max(z)/(1 − q)` bounds the displacement. Applying the entrywise
bound once more gives `|y − x| ≤ z + gρ`. The solver returns these
component intervals rounded outward, along with exact `defect = q` and
`radius = ρ`. Thus a zero radius can still yield an interval of positive
width if a point solution has a repeating decimal expansion.

The order is limited to 32 and the output precision to 1 through 4096
significant digits. Every nonzero endpoint must have at most 1024
coefficient digits, adjusted exponent below 1024 and scale at most
1024. These limits bound powers of ten before exact conversion.
The cost is O(n³) rational operations and O(n²) rational entries.
Large intermediate integers can still make a small system expensive.
The empty system returns empty bounds with both diagnostics zero.

## Symmetric decimal eigenpairs

Import `DecimalSymmetricEigen` to compute the spectrum of a small,
real symmetric matrix of `Decimal` entries. The input is borrowed and
may be a view. The result owns eigenvalues in nondecreasing order and
a matrix with the corresponding eigenvectors as columns. Signs and
bases of repeated eigenspaces are arbitrary.

```rust
# #[cfg(feature = "nalgebra")] {
use nalgebra::Matrix2;
use numkit::{Context, Decimal};
use numkit_arrays::DecimalSymmetricEigen;

let a = Matrix2::new(2, -1, -1, 2).map(Decimal::from);
let mut cx = Context::new(24)?;
let result = a.decimal_symmetric_eigen(&Decimal::new(1, 25), 8, &mut cx)?;
assert_eq!(result.values, [Decimal::ONE, Decimal::from(3)]);
assert_eq!(result.rotations, 1);
assert!(result.max_residual < Decimal::new(1, 22));
assert!(result.max_orthogonality_error < Decimal::new(1, 22));
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Cyclic Jacobi sweeps visit each pair p < q in row order. A rotation
eliminates the current off-diagonal entry if its magnitude exceeds the
absolute tolerance. For `d = A[q,q] − A[p,p]` and `b = 2 A[p,q]`, compute
the tangent as b / (d + sign(d) hypot(d, b)), taking sign(0) = 1. The
denominator adds magnitudes. Each rotation updates both triangles
symmetrically and accumulates the same change of basis in the vectors.
Rotations use half-even rounding at 12 extra digits with wide exponent
limits. The caller's context rounds the final values and vectors.
Status includes both stages with traps deferred.

The largest off-diagonal magnitude is checked initially and after every
sweep. A zero budget only checks the initial matrix. A zero tolerance
requires all working off-diagonal entries to vanish and can exhaust the
budget or reach an arithmetic limit. `EigenError::NoConvergence` reports
the number of completed sweeps and the remaining maximum.

Use the diagnostics to assess the returned approximation separately
from the stopping criterion. For the original input A, returned vectors
V and diagonal D of returned values, the diagnostics give the largest
absolute entries of A V − V D and Vᵀ V − I. Each diagnostic uses exact
decimal dot products with room for carry digits and rejects any inexact
finalization. A small residual can coexist with poor accuracy in individual
eigenvectors, particularly for clustered eigenvalues. The solver provides
no certified enclosures.

Symmetry is checked before rounding. Order is limited to 16, sweeps to
64 and context precision to 512 digits. Nonzero inputs including the
tolerance require at most 512 digits and absolute adjusted exponent at
most 512. Zero entries are normalized. Intermediate rotation results
and returned eigenpairs have an absolute adjusted exponent limit of
4,096. Exact dot products admit up to 32,768 decimal places of span.
Overflow and underflow are errors. The empty matrix has no eigenpairs
and both error measures are zero. Each sweep and the final diagnostics
cost O(n³) arithmetic with O(n²) storage.

## Exact products

`exact_dot` sums the products at corresponding coordinates, including
all coordinates of matrices. It rejects nonfinite inputs. An empty pair
yields the accumulator's empty state. Choose the final scale, rounding
mode or context using the returned numkit accumulator.

| Element | Accumulator | Limits |
| --- | --- | --- |
| Fixed, Numeric, BID and DPD | `ExactDot<T>` | Scalar count and available storage |
| Compact64, Scaled and DotNetDecimal | `SparseDot<T>` | 32 distinct base-10¹⁸ positions, including canceled positions |
| Decimal | `DecimalDot` | Default `MAX_PRECISION` span across exact products |
| All rational widths | `RationalDot` | Available memory, with bounded inputs widened before multiplication |

## Matrix products with scaling and addition

`CheckedGemm` evaluates αAB + βC. A is m × k, B is k × n and C is
m × n. Supply rational scales and three matrices of the same element
type. Each output entry reaches the closure as an exact `Rational`, so
the closure can round once or use `Ok` to keep the ratio. The adapters
accept the same built-in numeric types as `CheckedMatMul`.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::{Decimal, Rational, Rounding};
use numkit_arrays::CheckedGemm;

let a = arr2(&[[Decimal::new(5, 1)]]);
let b = arr2(&[[Decimal::new(1, 1)]]);
let half = Rational::new(1, 2)?;
// 0.5 × 0.1 + 0.5 × 0.1 = 0.1, even though 0.05 rounds to 0.0.
let result = a.checked_gemm(&Rational::ONE, &b, &half, &b, |x| {
    Ok(x.to_decimal_scale(1, Rounding::HalfEven)?.0)
})?;
assert_eq!(result, b);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

All three inputs are borrowed and can overlap, including strided views.
The result owns its storage in row-major order for ndarray or column-major
order for nalgebra. With k = 0 the result is βC. A zero scale still
requires finite, convertible entries. Shape checks precede arithmetic and
`Error::Element` indexes the result in storage order. Conversions discard
signed zeros and decimal quantum. The exact rational path can expand large
decimal exponents and rejects values beyond the scalar conversion limits.

## Matrix products

Import `CheckedMatMul` to multiply two matrices. For an m × k left input
and a k × n right input, `checked_matmul` computes each of the m × n
entries with its own exact dot product. The closure receives a completed
accumulator and chooses how to finish it. This permits a different output
scale, a caller's decimal context, per-entry status flags or exact ratios.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::{Fixed32, Rounding};
use numkit_arrays::CheckedMatMul;

type T = Fixed32<1>;
let a = arr2(&[[T::from_raw(5), T::from_raw(5)]]);
let b = arr2(&[[T::from_raw(1)], [T::from_raw(1)]]);
// Each 0.05 would round to zero on its own. Round their sum once.
let result = a.checked_matmul(&b, |dot| dot.finish_round::<1>(Rounding::HalfEven))?;
assert_eq!(result[(0, 0)], T::from_raw(1));
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

```rust
# #[cfg(feature = "nalgebra")] {
use nalgebra::{RowVector2, Vector2};
use numkit::{Rational, Rational32};
use numkit_arrays::CheckedMatMul;

let h = Rational32::new(1, 2)?;
let row = RowVector2::new(h, h);
let col = Vector2::new(h, h);
let result = row.checked_matmul(&col, |dot| Ok(dot.into_inner()))?;
assert_eq!(result[(0, 0)], Rational::new(1, 2)?);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Use two-dimensional ndarray arrays or views, or static or dynamic nalgebra
matrices. Logical indexing respects input strides. An empty inner dimension
passes an empty accumulator to the closure for each entry. Empty output
dimensions make no calls. Incompatible shapes and output capacity failures
give `Error::Shape` before any scalar work. On failure, `Error::Element`
indexes the output in row-major order for ndarray and column-major order
for nalgebra. No partial matrix is returned. Changes made by earlier calls,
such as flags set in a captured context, remain visible.

Run `cargo test --locked --features ndarray`,
`cargo test --locked --features nalgebra` and
`cargo test --locked --all-features` in this directory.
