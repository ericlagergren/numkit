# numkit-arrays

This standalone crate adds checked arithmetic to ndarray 0.17.2,
nalgebra 0.35.0 and faer 0.24.4. Use a path dependency on
`integrations/arrays`, enable any combination of `ndarray`, `nalgebra` and
`faer`, and import `CheckedArray`. The adapter uses numkit's `alloc` feature.
All three array libraries are optional and disabled by default.

## faer matrices

The `faer` feature implements `CheckedArray` and `CheckedMatMul` for
`Mat`, `MatRef` and `MatMut`. Both inputs are borrowed for reading.
Transposed, reversed and padded views can share storage. faer supplies
matrix storage and numkit supplies scalar arithmetic. This adapter does
not implement faer's floating-point traits or call its native GEMM kernels.

```rust
# #[cfg(feature = "faer")] {
use faer::MatRef;
use numkit::Rational;
use numkit_arrays::{CheckedArray, CheckedMatMul};

let data = [Rational::new(1, 2)?, Rational::new(1, 3)?];
let row = MatRef::from_row_major_slice(&data, 1, 2);
let reversed = row.reverse_cols();
let dot = row.exact_dot(&reversed)?.into_inner();
assert_eq!(dot, Rational::new(1, 3)?);
let out = row.checked_matmul(&reversed.transpose(), |s| Ok(s.into_inner()))?;
assert_eq!(out[(0, 0)], dot);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

The faer adapter reserves and initializes the result before filling it.
`CheckedArray` requires a scalar implementing `Default` and `CheckedMatMul`
requires this for its output type. Zero-sized output elements are rejected
with `Error::Shape`. All built-in numkit dot product scalars are supported.

## ndarray and nalgebra examples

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
The result is an owned ndarray with the left operand's dimension type,
a nalgebra `DMatrix` or a faer `Mat` with the same row and column counts.

Shape errors carry both shapes and precede scalar checks. An arithmetic
error gives the first failing zero-based offset in logical iteration
order, row-major for ndarray and column-major for nalgebra and faer. No partial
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

Use two-dimensional ndarray arrays, nalgebra matrices or faer matrices.
Logical indexing respects input strides. An empty inner dimension
passes an empty accumulator to the closure for each entry. Empty output
dimensions make no calls. Incompatible shapes and output capacity failures
give `Error::Shape` before any scalar work. On failure, `Error::Element`
indexes the output in row-major order for ndarray and column-major order
for nalgebra and faer. No partial matrix is returned. Changes made by earlier calls,
such as flags set in a captured context, remain visible.

Run `cargo test --locked --features ndarray`,
`cargo test --locked --features nalgebra`,
`cargo test --locked --features faer` and
`cargo test --locked --all-features` in this directory.
