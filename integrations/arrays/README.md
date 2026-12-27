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

## Compact decimal SVD

Import `DecimalSvd` to decompose an m × n matrix of `Decimal` values as
A ≈ U diag(σ) Vᵀ. The result owns r positive singular values in decreasing
order with ties allowed. The matching vector columns form an m × r matrix
U and an n × r matrix V. The result stores V in column form. An empty
or all-zero matrix has r = 0. The method accepts borrowed strided inputs.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::{Context, Decimal};
use numkit_arrays::DecimalSvd;

// A tiny component separates two nearly parallel columns.
let e = Decimal::new(1, 30);
let a = arr2(&[
    [Decimal::ONE, Decimal::ONE],
    [e.clone(), Decimal::ZERO],
    [Decimal::ZERO, e.clone()],
]);
let mut cx = Context::new(24)?;
let result = a.decimal_svd(&Decimal::new(1, 23), &Decimal::ZERO, 8, &mut cx)?;
assert_eq!(result.singular_values[1], e);
assert!(result.max_residual < Decimal::new(1, 22));
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

One-sided Jacobi sweeps rotate the columns of A directly. The example's
smaller singular value is 10⁻³⁰. Forming Aᵀ A at this precision would
round 1 + 10⁻⁶⁰ to 1 in both diagonal entries and lose that value.
For each pair the solver accumulates the column dot product and the
difference of squared norms separately with exact products. Each rotation
updates both the working columns and the right singular vectors. The
working column norms give σ and normalization gives U. For a wide matrix
the solver uses Aᵀ and swaps the factors back.

Choose the stopping and truncation policies for the data.

- The dimensionless `tolerance` in `[0, 1)` limits the largest absolute
  normalized dot product of active columns at working precision. The
  solver checks it before any sweeps and after each complete sweep.
  Exhaustion returns `SvdError::NoConvergence` with the last maximum.
- The absolute `cutoff` removes working columns of norm at or below the
  threshold, including before the first rotation. A positive cutoff
  can remove signal and the result depends on the working basis.
  Zero only removes exact working zeros. Dependent input columns may
  produce tiny nonzero columns after rounding. The retained count
  cannot certify rank.

The three error measures give exact largest absolute entries of
A − U diag(σ) Vᵀ, Uᵀ U − I and Vᵀ V − I for the original A and the
returned factors. They can have more digits than the context precision.
Use these checks to assess the approximation after rounding or truncation.
Vectors within a repeated singular subspace can vary.

Each dimension is limited to 16, the sweep budget to 64 and precision
to 512 digits. Nonzero inputs including both thresholds require at most
512 digits and absolute adjusted exponent at most 512. Working arithmetic
uses 16 extra digits, half-even rounding and wide exponent bounds.
The caller's context rounds the factors and accumulates status from both
stages with deferred traps. Zeros are normalized. The solver rejects
nonfinite inputs, overflow, underflow, working or output components with
absolute adjusted exponent above 4,096 and dot product spans above 32,768
places. With k = min(m, n), each sweep and the final checks take O(m n k)
arithmetic and working storage is O(m n) for nonempty inputs.
