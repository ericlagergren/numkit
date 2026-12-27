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

## Verified interval determinants

Use `VerifiedDeterminant` on square matrices of `Interval<Decimal>`.
The answer encloses the determinants of **all** real matrices whose
entries independently lie in those intervals. Excluding zero certifies
that every member is nonsingular. A result of [0, 0] proves that every
member is singular. Other results containing zero can be inconclusive.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::{Decimal, Interval};
use numkit_arrays::VerifiedDeterminant;

let unit = Interval::new(Decimal::ZERO, Decimal::ONE)?;
let two = Interval::singleton(Decimal::from(2))?;
let a = arr2(&[[two.clone(), unit.clone()], [unit, two]]);
let bounds = a.verified_determinant(12)?;
assert_eq!(bounds, Interval::new(Decimal::from(3), Decimal::from(4))?);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Each elimination step chooses a pivot interval with the greatest
distance from zero anywhere in the remaining block. The distance must
be positive, so every admissible matrix can use the same pivot. Row
and column swaps each reverse the determinant sign. For a pivot p,
row r, column c and remaining block B, the determinant after swaps is
`p det(B − (c/p)r)`. The directed quotient and fused multiply-add
enclose every entry of that smaller block. Repeating the identity
and multiplying the bounds outward proves containment even when
intermediate entries are correlated.

The last one or two rows are evaluated directly. If every candidate
pivot contains zero, the algorithm finishes without division. Up to
order eight it expands along the last row of each minor, storing
results by column subset. For larger blocks, Hadamard’s inequality
bounds the absolute determinant by the product of the row norms.
The algorithm rounds the sum of squares in each row and their product
outward, then takes one outward square root for a symmetric bound.
The empty determinant is one.

Order is limited to 32 and precision to 1 through 4096 significant
digits. Each nonzero endpoint can have at most 4096 digits and an
adjusted exponent from −4096 through 4096. Arithmetic uses 16 extra
digits and normal adjusted exponents from −524288 through 524288.
Arithmetic failures propagate, including overflow. Rounding the
result outward to the requested precision controls endpoint length.
The enclosure can still be wide because of input uncertainty,
repeated dependencies or cancellation. Increasing precision can
reduce rounding errors. The working matrix takes O(n²) entries,
the elimination takes O(n³) interval operations and the minor table
holds at most 256 entries.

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
