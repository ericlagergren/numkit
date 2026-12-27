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

## Decimal Cholesky factorization

Use `DecimalCholesky` for a real symmetric positive definite matrix.
The factor owns its lower triangle, including explicit zeros above the
diagonal. Reuse it with several right-hand sides. Both methods respect
input strides. An empty square matrix and vector are valid.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::{arr1, arr2};
use numkit::{Context, Decimal};
use numkit_arrays::DecimalCholesky;

let a = arr2(&[[4, 2], [2, 5]]).mapv(Decimal::from);
let b = arr1(&[6, 7]).mapv(Decimal::from);
let mut cx = Context::new(24)?;
let factor = a.decimal_cholesky(&mut cx)?;
assert_eq!(factor.lower()[(1, 0)], Decimal::ONE);
assert_eq!(factor.solve(&b, &mut cx)?, arr1(&[Decimal::ONE, Decimal::ONE]));
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

The factorization checks both triangles and computes exact rational
Schur complements. A nonpositive pivot rejects the matrix before any
rounding. For a positive pivot d and active column v, the corresponding
factor entry is vᵢ/√d. The implementation takes the signed square root
of vᵢ²/d. Before the root, it keeps 2p+4 significant places with
`ZeroFiveUp` to distinguish values just above or below a squared
rounding boundary. Roots use the caller's rounding mode and precision p.

Solving uses the **stored decimal factor**. Forward and backward
substitution accumulate each residual with `DecimalDot`, round it once
and then divide in the supplied context. Ill conditioning can amplify
rounding errors. Check residuals against the original matrix. Increasing
only the solve precision cannot recover discarded factor digits.

The limits are order 32, precision 1024, and at most 1024 coefficient
digits and absolute adjusted exponent 1024 for each nonzero input.
Stored rational numerators and denominators are limited to 8192 bits
each. Temporary products can be wider. Each substitution residual has a
32,768-place span limit. Exceeding these budgets returns
`CholeskyError::Limit` without a partial output. Status flags raised
before an error remain set. Overflows and underflows return an arithmetic
error, including a directed overflow to a finite value. Traps remain
deferred until checked by the caller.

Factorization takes O(n³) rational operations and O(n²) stored entries.
Each subsequent solve takes O(n²) decimal operations.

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
