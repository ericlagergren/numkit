# numkit-arrays

This standalone crate adds checked arithmetic to ndarray 0.17.2,
nalgebra 0.35.0 and faer 0.24.4. Use a path dependency on
`integrations/arrays`, enable any combination of `ndarray`, `nalgebra` and
`faer`, and import `CheckedArray`. The adapter uses numkit's `alloc` feature.
All three array libraries are optional and disabled by default.

## Compressed sparse matrices

Use `CsrMatrix<T>` for compressed rows and `CscMatrix<T>` for compressed
columns. These owned types work with all optional array features disabled.
The constructor takes the shape, offsets, minor indices and values.
Storage is zero-based. Each segment has strictly increasing indices,
so unsorted or duplicate coordinates give `SparseError::Order`. Offsets
start at zero, never decrease and end at the stored count. Equal adjacent
offsets represent an empty row or column.

```rust
use numkit::Rational as Q;
use numkit_arrays::CsrMatrix;

// [1  0  2]
// [0  0  0]
// [0 -1  0]
let a = CsrMatrix::new(3, 3, vec![0, 2, 2, 3], vec![0, 2, 1],
                       vec![Q::ONE, Q::from_integer(2), -Q::ONE])?;
let x = [Q::new(1, 2)?, Q::ONE, Q::new(1, 3)?];
let c = a.into_csc()?;
let y = c.exact_matvec(&x)?;
let values: Vec<_> = y.into_iter().map(|dot| dot.into_inner()).collect();
assert_eq!(values, [Q::new(7, 6)?, Q::ZERO, -Q::ONE]);
assert_eq!(c.column(1).unwrap().0, &[2]);
# Ok::<(), Box<dyn std::error::Error>>(())
```

`exact_matvec` returns one unrounded `DotElement` accumulator per row.
The vector must have one entry per column. Empty rows give empty states.
Absent entries skip the corresponding scalar product, even for a
nonfinite vector value. Explicit zeros count toward `nnz()` and participate
in arithmetic, so a stored zero multiplied by infinity is an error.
Both formats process the stored products of each row in increasing
column order. A failure reports the first offending row and column in
the matrix's storage order, which can differ between CSR and CSC.

`transpose()` exchanges the dimensions and compression direction in
constant time using the same buffers. `into_csr()` and `into_csc()` keep
the shape, count entries by destination segment and move them by a
stable permutation. Visiting source segments in order gives increasing
destination indices. Each swap places an entry at its final position.
Conversion needs no scalar cloning or arithmetic and preserves signed
zeros, decimal quanta and NaN payloads. Both conversion and multiplication
take O(rows + columns + stored entries) work plus scalar arithmetic.

Neither construction nor transpose allocates new buffers. Large shapes
are possible because only the compressed axis needs an offset array.
Conversion and multiplication check byte counts and reserve new storage
before filling it. The default limit is 256 MiB. The `_with_limit` methods
accept a byte limit per call.

- Conversion charges one `usize` per output offset plus one per stored
  entry. Conversion consumes the input even on failure.
- Multiplication charges the element storage of the dense accumulator
  vector, with a minimum charge of one byte per row.

These limits exclude existing inputs, allocation overhead and internal
scalar allocations. Each accumulator retains its own arithmetic limits.
An exceeded budget gives `SparseError::Limit`. Unrepresentable sizes
and reservation failures give `SparseError::Capacity`.

### Exact sparse conjugate gradients

For a **symmetric positive-definite** `Rational` matrix, use
`conjugate_gradient(b, tolerance, max_steps)` in either storage direction.
The solver checks numerical symmetry, allowing an explicit zero opposite
an absent entry. Positive definiteness is a caller precondition.
The returned report includes the last completed iterate, its exact
squared Euclidean residual norm, the step count and the stopping reason.

```rust
use numkit::Rational as Q;
use numkit_arrays::{CgStop, CsrMatrix};

let a = CsrMatrix::new(2, 2, vec![0, 2, 4], vec![0, 1, 0, 1],
                       [4, 1, 1, 3].map(Q::from_integer).to_vec())?;
let b = [1, 2].map(Q::from_integer);
let first = a.conjugate_gradient(&b, &Q::ZERO, 1)?;
assert_eq!(first.stop, CgStop::StepLimit);
assert_eq!(first.residual_squared, Q::new(5, 16)?);
let solved = a.conjugate_gradient(&b, &Q::ZERO, 2)?;
assert_eq!(solved.stop, CgStop::Converged);
assert_eq!(solved.solution, [Q::new(1, 11)?, Q::new(7, 11)?]);
# Ok::<(), Box<dyn std::error::Error>>(())
```

Start at x = 0 with r = b and search direction p = r. At each step,
α = (rᵀr)/(pᵀAp), x becomes x + αp and r becomes r − αAp. Since these
updates are exact, r remains b − Ax. The new direction is r plus the
previous p times the ratio of the new to the old squared residual norm.
The solver checks ‖r‖₂ ≤ tolerance before the first update and after
each completed update, comparing squared values. For positive-definite
inputs the nonzero search directions are A-conjugate and hence linearly
independent, so the iteration cap is min(max_steps, n) at order n.
Nonpositive curvature pᵀAp violates the precondition and stops the run
before the failed step. Convergence on one response alone does not
establish positive definiteness.

With s stored entries, symmetry checking takes O(n + s log(n + 1))
comparisons using binary searches. Each update costs O(n + s) rational
operations. `conjugate_gradient_with_limit` takes a fourth argument
limiting the element storage of four length-n vectors, including the
solution. The default is 256 MiB. Numerators and denominators can grow
rapidly and internal allocations are outside that budget.

### Decimal conjugate gradients

Use `conjugate_gradient_at(b, tolerance, max_steps, precision)` with a
symmetric positive-definite CSR or CSC matrix of `Decimal` entries.
Symmetry is checked and positive definiteness is a caller assumption.
The solver rounds solution and direction coordinates to `precision`
significant digits, ties to even. It evaluates products and coefficients
as exact rationals. Every residual uses the actual rounded solution x
and the original b and A, including digits beyond the working precision.

```rust
use numkit::{Decimal as D, Rational};
use numkit_arrays::{CsrMatrix, DecimalCgStop};

let a = CsrMatrix::new(1, 1, vec![0, 1], vec![0], vec![D::new(3, 0)])?;
// At three significant digits the scalar line search returns 0.333.
let r = a.conjugate_gradient_at(&[D::ONE], &D::ZERO, 2, 3)?;
assert_eq!(r.solution, [D::new(333, 3)]);
assert_eq!(r.residual_squared, Rational::new(1, 1_000_000)?);
assert_eq!(r.stop, DecimalCgStop::Stagnation);
# Ok::<(), Box<dyn std::error::Error>>(())
```

Start at zero with r = b and p = round(r). A direction can already
differ from r at the first step. For positive curvature c = pᵀAp,
minimizing xᵀAx / 2 − bᵀx along p gives α = rᵀp / c. Form
x′ = round(x + αp) and recompute r′ = b − Ax′. If another step is
needed, take β = −r′ᵀAp / c so that r′ + βp is A-orthogonal to p
before rounding. Use p′ = round(r′ + βp). Each round acts just once
per coordinate after the full exact update.

Convergence requires ‖r‖₂ ≤ tolerance and takes priority, including
at zero steps. `Stagnation` means an update left x unchanged (counted)
or a further step had a zero direction (uncounted). A nonzero direction
with c ≤ 0 gives `NonPositiveCurvature` without changing the iterate.
Rounding can lead to cycles or more steps than the matrix order. Check
`stop` and the exact `residual_squared` even for positive-definite input.

Choose 1–4096 digits. Nonzero inputs require ≤1024 coefficient digits
and absolute stored exponent ≤1024. Zeros may have any quantum.
Rounded nonzero coordinates have absolute adjusted exponent ≤4096.
Each update takes O(n + s) rational operations for order n and s stored
entries, including two sparse products. `conjugate_gradient_at_with_limit`
takes a fifth argument for buffer bytes (default 256 MiB). It covers
the decimal result, five length-n rational vectors and s rational matrix
values. Internal coefficient allocations are excluded.

### Exact restarted GMRES

Use `gmres(b, tolerance, restart, max_steps)` on a square CSR or CSC
matrix of `Rational` entries, including nonsymmetric systems. The initial
vector is zero. Each cycle minimizes the Euclidean residual norm over
successively larger Krylov spaces, starting from the previous iterate.
The result includes the exact squared residual, completed projections,
number of new cycles after the first, and a stopping reason.

```rust
use numkit::Rational as Q;
use numkit_arrays::{CsrMatrix, GmresStop};

// This rotation needs two directions. Its first projection is zero.
let a = CsrMatrix::new(2, 2, vec![0, 1, 2], vec![1, 0], vec![-Q::ONE, Q::ONE])?;
let b = [Q::ONE, Q::ZERO];
let one = a.gmres(&b, &Q::ZERO, 1, 2)?;
assert_eq!(one.stop, GmresStop::Stagnation);
let two = a.gmres(&b, &Q::ZERO, 2, 2)?;
assert_eq!(two.stop, GmresStop::Converged);
assert_eq!(two.solution, [Q::ZERO, -Q::ONE]);
# Ok::<(), Box<dyn std::error::Error>>(())
```

Begin a cycle with residual r₀. The first direction is r₀ and each
subsequent direction starts from the previous image. For a direction p,
orthogonalize w = Ap against earlier images, applying the same corrections
to p so w = Ap still holds. These subtractions change only lower powers
of A, so the first k images span the columns Ar₀, …, Aᵏr₀. Projecting
the current residual onto w and subtracting that projection leaves
the residual orthogonal to all k images. Adding the same multiple of
p to the solution therefore realizes the exact least-squares minimum
over the initial cycle iterate plus span(r₀, …, Aᵏ⁻¹r₀).

Convergence at ‖b − Ax‖₂ ≤ tolerance takes priority over step exhaustion.
If w vanishes during orthogonalization, the image space is invariant
under A and the current Krylov space cannot improve the residual. This
returns `InvariantSubspace` without counting a failed projection. If a
whole cycle leaves the norm unchanged and steps remain, all projections
in it were zero and restarting would repeat it. This gives `Stagnation`.

The restart length must be positive. With order n, s stored entries and
k = min(n, restart, max_steps), each projection takes O(s + n k) rational
operations. `gmres_with_limit` takes a fifth argument limiting storage
for 2 n (1 + k) rationals. The default is 256 MiB. Large bit lengths
and internal coefficient allocations can still make exact iteration
expensive.

### Exact symmetric Lanczos projection

For a symmetric CSR or CSC matrix A of rationals, use
`lanczos(seed, max_steps, bisections)` to estimate eigenvalues from
the subspace generated by a nonzero seed. The report gives the exact
diagonal and squared off-diagonals of the symmetric tridiagonal
projection T, a bracket for each eigenvalue of T (Ritz value) in
increasing order, and a squared residual bound for each midpoint.

```rust
use numkit::Rational as Q;
use numkit_arrays::{CsrMatrix, LanczosStop};

let a = CsrMatrix::new(2, 2, vec![0, 1, 2], vec![0, 1],
    vec![Q::from_integer(-3), Q::from_integer(4)])?;
// Both eigenvalues lie at the endpoints of the starting hull.
let r = a.lanczos(&[Q::ONE, Q::ONE], 2, 0)?;
assert_eq!(r.stop, LanczosStop::InvariantSubspace);
assert_eq!(r.estimates[0].midpoint(), Q::from_integer(-3));
assert_eq!(r.estimates[1].midpoint(), Q::from_integer(4));
assert_eq!(r.estimates[1].residual_squared_upper, Q::ZERO);
# Ok::<(), Box<dyn std::error::Error>>(())
```

The recurrence uses unnormalized orthogonal directions qⱼ starting
at the seed q₀. Write dⱼ = qⱼᵀqⱼ, αⱼ = qⱼᵀAqⱼ / dⱼ and βⱼ = dⱼ / dⱼ₋₁
for j ≥ 1, with β₀ = 0. Subtract αⱼqⱼ and, after the first step,
βⱼqⱼ₋₁ from Aqⱼ to form qⱼ₊₁. Symmetry gives exactly these two
orthogonalization coefficients and zero inner products with earlier
directions. In the normalized basis, T has diagonal α and off-diagonals
√β. For k completed steps the final βₖ is `coupling_squared`.

Every Ritz value is a Rayleigh quotient of A, hence within the
Gershgorin hull. At a rational probe x, count sign changes among the
leading determinants of xI − T starting with 1 and skipping zeros.
The three-term determinant recurrence makes the neighbors of an
interior zero opposite in sign. A terminal zero gives the count
immediately to its right, so the result counts Ritz values strictly
above x. All internal off-diagonals are nonzero, giving simple Ritz
values. Exact hits at the hull endpoints and during bisection return
points. A single step gives a point directly. Coarse brackets may overlap.

For an enclosed Ritz value λ, let y be its exact unit eigenvector in
the projected basis and u the corresponding unit vector in the original
space. With bracket midpoint μ, orthogonality gives
‖Au − μu‖₂² = βₖ yₖ₋₁² + (λ − μ)². To bound the last coordinate, start
with zₖ = 0 and zₖ₋₁ = 1. For i from k−1 down to 1 use
zᵢ₋₁ = (λ − αᵢ) zᵢ − βᵢ₊₁ zᵢ₊₁. Solving the tridiagonal equations
backward gives (yᵢ₋₁ / yₖ₋₁)² = zᵢ₋₁² / (βᵢ ⋯ βₖ₋₁).
Evaluate that recurrence over the whole bracket with rational intervals.
Adding lower bounds on these squared ratios to 1 bounds 1 / yₖ₋₁²
from below. The squared half-width covers the midpoint term.

By the spectral theorem at least one eigenvalue of A is within
`residual_squared_upper` in squared distance of μ. Midpoints need
not be eigenvalues. Several estimates can witness the same eigenvalue.
If the coupling vanishes the subspace is invariant, so all Ritz values
belong to the original spectrum. Even then a seed can miss entire
eigenspaces and hide multiplicities.

Choose 1–64 steps and 0–128 bisections per estimate. With order n,
s stored entries and at most k steps, the projection and brackets take
O(k (n + s) + k² (1 + bisections)) rational operations after checking
symmetry by binary search. `lanczos_with_limit` takes a fourth argument
limiting buffer bytes (default 256 MiB). With m = min(n, max_steps),
it reserves three length-n rational vectors, 2m − 1 rational recurrence
entries and m estimates. Internal allocations for coefficients are
excluded. Large numerator and denominator bit lengths can dominate cost.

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

## Exact pseudoinverses and minimum-norm fits

For an `m × n` matrix of `Rational` or `Complex<Rational>` entries,
`exact_pseudoinverse` returns the `n × m` Moore–Penrose inverse A⁺
and the rank. Both ndarray and
nalgebra borrow the input and return an owned column-major matrix.
`exact_minimum_norm` computes x = A⁺b, the unique vector of least
Euclidean norm among all minimizers of ‖Ax − b‖. Supply any intercept
column explicitly.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::{arr1, arr2};
use numkit::Rational as Q;
use numkit_arrays::{ExactMinimumNorm, ExactPseudoinverse};

let a = arr2(&[[1, 1], [2, 2]]).mapv(Q::from_integer);
let b = arr1(&[1, 3]).mapv(Q::from_integer);
let p = a.exact_pseudoinverse()?;
assert_eq!(p.rank, 1);
let fit = a.exact_minimum_norm(&b)?;
// Every least-squares solution sums to 7/5. The shortest splits it equally.
assert_eq!(fit.coefficients, arr1(&[Q::new(7, 10)?, Q::new(7, 10)?]));
assert_eq!(&p.matrix[(0, 0)] * &b[0] + &p.matrix[(0, 1)] * &b[1],
           fit.coefficients[0]);
assert_eq!(fit.residual_sum_squares, Q::new(1, 5)?);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Greville's column recursion starts with an empty matrix. Given P = A⁺
and a new column a, compute d = Pa and c = a − Ad. The new inverse
consists of P − d w above the row w. If c is nonzero, the rank rises
by one and w = cᵀ/(cᵀc). Otherwise w = dᵀP/(1 + dᵀd), including for
zero columns. Both tests and divisions use exact rational arithmetic.

To see why the update works, multiply the augmented matrix by the
new inverse. This gives AP plus the orthogonal projector onto c when
c is nonzero, or just AP when c is zero. In the opposite order the
product is diag(PA, 1) in the independent case. In the dependent case
it subtracts the projector onto (d, −1) from diag(PA, 1), since PA d = d.
These are the orthogonal projectors onto the new column and row spaces.
The inverse also annihilates vectors orthogonal to the new columns.
Thus it satisfies the Moore–Penrose identities. The residual of A⁺b
is orthogonal to the columns and the coefficients lie in the row
space, which gives the stated minimum-norm property.

For complex data use the Hermitian inner product throughout this
argument. The update row is cᴴ/(cᴴc) or dᴴP/(1 + dᴴd). The rank counts
independent complex columns. The response has complex rational entries
and the loss ∑ |(Ax − b)ᵢ|² is a real `Rational`. For example, the
row [1, i] has squared norm two despite its unconjugated square sum
being zero.

```rust
# #[cfg(feature = "nalgebra")] {
use nalgebra::{SMatrix, SVector};
use numkit::{Complex, Rational as Q};
use numkit_arrays::{ExactMinimumNorm, ExactPseudoinverse};

let one = Complex::new(Q::ONE, Q::ZERO);
let i = Complex::new(Q::ZERO, Q::ONE);
let a = SMatrix::<_, 1, 2>::from_row_slice(&[one.clone(), i.clone()]);
let p = a.exact_pseudoinverse()?;
assert_eq!(p.matrix[(1, 0)], Complex::new(Q::ZERO, Q::new(-1, 2)?));
let b = SVector::<_, 1>::new(Complex::new(Q::from_integer(2), Q::ZERO));
let fit = a.exact_minimum_norm(&b)?;
assert_eq!(fit.coefficients.as_slice(), [one, -i]);
assert_eq!(fit.residual_sum_squares, Q::ZERO);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Wide inputs use (Aᵀ)⁺ = (A⁺)ᵀ. This ordinary transpose is valid over
both fields, since transposing a Hermitian projector preserves its
Hermitian property and all four identities carry over. Nonempty shapes
require O(m n min(m, n)) rational operations and O(m n) stored rationals.
Bit lengths and the cost of each operation can grow. Dense workspace
reservation failures give `SolveError::Capacity`. The response length
must equal m even for an empty shape. Zero rows give n zero coefficients,
and zero columns give an empty coefficient vector with loss bᵀb.

## Exact least squares

For a design matrix of `Rational` predictors, use `ExactLeastSquares` to
fit one response. Include a column of ones for an intercept. Both methods
return the coefficients in design-column order, the sum of squared residuals
and a count of active rows. The coefficients use an ndarray `Array1` or a
nalgebra `DVector`. All input matrices and vectors are borrowed.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::{arr1, arr2};
use numkit::Rational as Q;
use numkit_arrays::ExactLeastSquares;

let x = arr2(&[[1,0],[1,1],[1,2],[1,3]]).mapv(Q::from_integer);
let y = arr1(&[1,3,5,99]).mapv(Q::from_integer);
let weights = [1,2,1,0].map(Q::from_integer);
let fit = x.exact_weighted_least_squares(&y, &weights)?;
assert_eq!(fit.coefficients, arr1(&[Q::ONE, Q::from_integer(2)]));
assert_eq!(fit.active_rows, 3);
assert_eq!(fit.residual_sum_squares, Q::ZERO);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

`exact_least_squares` assigns unit weights. The weighted method minimizes
Σ wᵢ (xᵢᵀβ − yᵢ)². A weight of zero excludes a row. Positive integers
give the same coefficients and residual sum as literal replication. Weights
may also be positive fractions. A length mismatch, negative weight or loss
of full column rank returns `FitError`. A design with zero columns gives
the zero prediction and an empty coefficient vector.

### Exact ridge regression

Use `ExactRidge` with ndarray or nalgebra to fit the same design with
a nonnegative penalty per column. Supply an explicit column of ones
with penalty zero to leave the intercept unpenalized. All values
are exact ratios. Neither method centers or rescales the data.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::{arr1, arr2};
use numkit::Rational as Q;
use numkit_arrays::ExactRidge;

// The unpenalized slope is 2. Penalizing only the slope halves it.
let x = arr2(&[[1,0],[1,1],[1,2]]).mapv(Q::from_integer);
let y = arr1(&[1,3,5]).mapv(Q::from_integer);
let fit = x.exact_ridge(&y, &[0,2].map(Q::from_integer))?;
assert_eq!(fit.coefficients, arr1(&[2,1].map(Q::from_integer)));
assert_eq!(fit.residual_sum_squares, Q::from_integer(2));
assert_eq!(fit.penalty, Q::from_integer(2));
assert_eq!(fit.objective(), Q::from_integer(4));
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

`exact_weighted_ridge` minimizes the unscaled sum

```text
Σᵢ wᵢ (xᵢᵀβ − yᵢ)² + Σⱼ λⱼ βⱼ².
```

`exact_ridge` sets every row weight to one. To preserve the coefficients
under a change of weight units, scale both the weights and the penalties
by the same positive factor. The report gives the weighted residual sum
and the penalty term separately. `active_rows` counts positive weights.

The system matrix is XᵀWX + diag(λ). Its quadratic form on a vector u
is the sum of the nonnegative terms wᵢ(xᵢᵀu)² and λⱼuⱼ². It can vanish
only when u is zero on every penalized coordinate and the remaining
columns annihilate u on the positive-weight rows. Thus the fit is unique
exactly when the unpenalized columns are independent on those rows.
All-positive penalties allow fewer rows than columns and give zero
coefficients if there are no active rows.

A penalty count mismatch or negative penalty gives `RidgeError`.
The `Fit` variant wraps existing fit errors, including `RankDeficient`
for a nonunique minimum. With all penalties zero the original
least-squares rank condition applies. At the solution, yᵀWy − βᵀXᵀWy
gives the entire objective. Subtracting the penalty gives the data
residual sum without rereading the design.

### Ridge leverage and leave-one-out errors

Use `ExactRidgeDiagnostics` when you also need a residual and leverage
for every design row. Pass zero penalties to diagnose ordinary least
squares. The report includes the fitted model, the sum of the leverages
(`effective_degrees_of_freedom`) and the weighted prediction residual sum
of squares (`weighted_press`).

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::{arr1, arr2};
use numkit::Rational as Q;
use numkit_arrays::ExactRidgeDiagnostics;

let x = arr2(&[[1],[1],[1]]).mapv(Q::from_integer);
let y = arr1(&[2,4,100]).mapv(Q::from_integer);
let weights = [1,3,0].map(Q::from_integer);
let report = x.exact_weighted_ridge_diagnostics(&y, &weights, &[Q::ZERO])?;
assert_eq!(report.rows[1].leverage, Q::new(3,4)?);
// Removing the second row leaves a prediction of 2 at that row.
assert_eq!(report.rows[1].leave_one_out_residual, Some(Q::from_integer(2)));
assert_eq!(report.weighted_press, Some(Q::from_integer(16)));
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Deleting a row removes its **entire weight**, with every other weight
and penalty held fixed. In particular, removing a row of frequency
three removes all three copies. A zero-weight row has leverage zero
and keeps its original residual. In the example its residual is 193/2
and its contribution to the weighted sum is zero.

Let A = XᵀWX + diag(λ). The leverage hᵢ = wᵢ xᵢᵀA⁻¹xᵢ lies in [0, 1].
Deleting row i subtracts wᵢ xᵢ xᵢᵀ from A. The resulting matrix is
positive semidefinite with determinant det(A) (1 − hᵢ). When hᵢ = 1,
the reduced fit is nonunique. The row's `leave_one_out_residual` and
the overall `weighted_press` are both `None` even if its fitted residual
is zero. Otherwise, a rank-one update gives the deleted residual
(yᵢ − xᵢᵀβ) / (1 − hᵢ). The report sums its square times wᵢ over the rows.

The diagnostic methods use one exact inverse for the coefficients and
leverages. They take O(n + np² + p³) rational operations and O(n + p²)
storage, with no separate fit per row. The fit-only methods avoid this
inverse and the extra row storage.

### Computational cost of the fit

Each solver builds one triangle of XᵀWX and the vector XᵀWy, using exact
ratios throughout. For n observations and p predictors this takes
O(np² + p³) rational operations and O(p²) stored ratios. Coefficient bit
lengths can grow with the data. The unpenalized residual sum uses
yᵀWy − βᵀXᵀWy and needs no second pass.

## Verified least squares

Use `VerifiedLeastSquares` to fit an interval response b against a
real interval design A. Every entry can vary independently. Include
a column of ones for an intercept. A certificate proves that each
admissible A has full column rank and encloses the unique minimizer
of ‖Ax − b‖² and the minimum loss. A single precision controls the
final outward decimal rounding.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::{arr1, arr2};
use numkit::{Decimal as D, Interval, Rational};
use numkit_arrays::{Verification, VerifiedLeastSquares};

let unit = Interval::singleton(D::ONE)?;
let half = D::new(5, 1);
let a = arr2(&[[unit.clone()], [Interval::new(-&half, half)?]]);
let b = arr1(&[Interval::singleton(D::ZERO)?, unit]);
let Verification::Certified { bounds, defect, radius } =
    a.verified_least_squares(&b, 6)? else {
    panic!("expected a uniform fit");
};
assert_eq!(defect, Rational::new(1, 4)?);
assert_eq!(radius, Rational::new(2, 3)?);
assert_eq!(bounds.residual_sum_squares,
    Interval::new(D::new(444444, 6), D::ONE)?);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Write A = M + Δ and b = d + δ with |Δ| ≤ E and |δ| ≤ f entrywise.
Use exact rational arithmetic for R = (MᵀM)⁻¹, P = RMᵀ, the midpoint
fit y = Pd and e = d − My. With w = f + E|y|, the normal equations
give Mᵀe = 0. Expanding the products therefore yields

- `|I − RAᵀA| ≤ |P| E + |R| Eᵀ (|M| + E) = B`
- `|RAᵀ(b − Ay)| ≤ |P| w + |R| Eᵀ (|e| + w) = h`

The term involving |e| matters even for an exact response. In the
example the midpoint fits zero and the nonzero second residual
provides the entire coefficient uncertainty.

When q = ‖B‖∞ < 1, every AᵀA is invertible. The coefficient displacement
x − y equals `RAᵀ(b − Ay) + (I − RAᵀA)(x − y)`, so its infinity norm
is bounded by ρ = ‖h‖∞/(1−q). The certificate reports q and ρ and
uses component radii r = h + ρ B1, where 1 is the all-ones vector.
For each row the absolute optimal residual is bounded below by
`max(0, |e| − w − (|M| + E)r)`. Sum the squares for a lower bound on
loss. Evaluating the objective at y gives the upper bound
`Σᵢ (|eᵢ| + wᵢ)²`. For a certified square design the loss is zero.

A deficient M (including any wide design) gives
`Verification::SingularMidpoint`. When q ≥ 1 verification is
`Unresolved`, even for some uniformly full-rank families. With zero
columns the coefficient vector is empty and the loss range is that
of bᵀb. Orders up to 32 rows and 16 columns use the [verified solve](#verified-interval-linear-systems)
precision and endpoint limits. For m rows and n columns the algorithm
uses O(m(n+1)² + n³) rational operations and O(m(n+1) + n²) storage.
Bit sizes can grow, especially near rank loss. The
[tests](tests/verified_least_squares.rs) compare against exact fits at
all 4,096 corners of a four-row design and response.

### Verified weighted least squares

`VerifiedWeightedLeastSquares` accepts one nonnegative interval
weight per observation. Each weight varies independently of every
other input. The certificate bounds all optimal coefficients and
the minimum weighted sum of squared residuals.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::{arr1, arr2};
use numkit::{Decimal as D, Interval, Rational};
use numkit_arrays::{Verification, VerifiedWeightedLeastSquares};

let one = Interval::singleton(D::ONE)?;
let a = arr2(&[[one.clone()], [one.clone()]]);
let b = arr1(&[Interval::singleton(D::ZERO)?, Interval::singleton(D::from(3))?]);
let weights = [one, Interval::new(D::ONE, D::from(3))?];
let Verification::Certified { bounds, defect, radius } =
    a.verified_weighted_least_squares(&b, &weights, 6)? else {
    panic!("expected a uniform fit");
};
assert_eq!(defect, Rational::new(1, 3)?);
assert_eq!(radius, Rational::new(1, 2)?);
assert_eq!(bounds.coefficients[0], Interval::new(D::new(15, 1), D::new(25, 1))?);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Let W denote the diagonal weights, C their midpoints and F their
radii. Form R = (MᵀCM)⁻¹, P = RMᵀ and y = PCd with the same notation
as for [unweighted fits](#verified-least-squares). The midpoint
normal equations imply MᵀCe = 0. Since
`RAᵀW − PC = P(W − C) + RΔᵀW`, its absolute value is bounded by
`S = |P| F + |R| Eᵀ (C + F)`. Use the same contraction test with

- `B = |P| C E + S (|M| + E)`
- `h = |P| C w + S (|e| + w)`

For the lower and upper loss bounds, multiply each squared term by
its lower and upper weight respectively. A zero weight removes a
row after validating its entries. A weight interval that includes
zero and positive values remains in the test. Certification proves
full column rank on the positive-weight rows of every assignment.
The unweighted limits apply before omitting rows. The
[tests](tests/verified_weighted_least_squares.rs) check exact integer
replication, equality with unit weights, zero weights, and 4,096
joint corners of design, response and weight intervals.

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

## Exact linear programming

`ExactLinearProgram` on an ndarray or nalgebra matrix A maximizes cᵀx
subject to Ax ≤ b and x ≥ 0. Both b and c can have either sign. For
example, the last row below imposes a lower bound on x₁.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::Rational as Q;
use numkit_arrays::{ExactLinearProgram, LpCertificate};

let a = arr2(&[[2, 1], [1, 2], [-1, 0]]).mapv(Q::from_integer);
let b = [4, 4, -1].map(Q::from_integer);
let result = a.exact_maximize(&b, &[Q::ONE, Q::ONE], 32)?;
let LpCertificate::Optimal { solution, objective, .. } = result.certificate
    else { panic!("expected a finite optimum") };
assert_eq!(solution, [Q::new(4, 3)?, Q::new(4, 3)?]);
assert_eq!(objective, Q::new(8, 3)?);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Every certificate is checked against the original inputs.

* `Optimal` gives x ≥ 0, dual multipliers y ≥ 0, and nonnegative slacks
  b − Ax and Aᵀy − c. Equality cᵀx = bᵀy attains the dual upper bound.
* `Infeasible` gives y ≥ 0 with Aᵀy ≥ 0 and bᵀy = −1. A feasible x
  would imply 0 ≤ yᵀAx ≤ −1.
* `Unbounded` gives a feasible x and a direction d ≥ 0 with Ad ≤ 0
  and cᵀd = 1. Each x + td for t ≥ 0 is feasible and gains t.

The two-phase simplex solver reverses rows with negative bounds and
maximizes the negative sum of their artificial variables. At value zero
it removes any remaining basic artificials before optimizing cᵀx.
Both phases use Bland's rule, choosing the lowest eligible variable
index on entry and the lowest basic index among minimum-ratio ties.
The pivot budget counts degenerate steps and cleanup across both phases.
Zero permits any outcome provable from the initial basis.

For m rows and n columns, each at most 32, the solver accepts up to
4096 pivots. It uses O((m+1)(m+n+1)) stored ratios and that many
rational operations per pivot or certificate check. Input numerators
and denominators may each use up to 512 bits. Reduced arithmetic results
are checked at 8192 bits per component, including during verification.
Temporary arithmetic can use more bits. Exhausting a limit returns
`LpError` without a certificate.

## Exact strictly convex quadratic programming

`ExactQuadraticProgram` on the constraint matrix A minimizes
½xᵀHx + cᵀx subject to Ax ≤ b and x ≥ 0. Use ndarray or nalgebra
rational matrices for both A and H. The following problem has an
unconstrained minimum at (5/7, 8/7). Adding x₁ + x₂ ≤ 1 moves it to
the interior of an edge.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::Rational as Q;
use numkit_arrays::{ExactQuadraticProgram, QpCertificate};

let a = arr2(&[[1, 1]]).mapv(Q::from_integer);
let h = arr2(&[[4, 1], [1, 2]]).mapv(Q::from_integer);
let c = [-4, -3].map(Q::from_integer);
let result = a.exact_minimize(&h, &c, &[Q::ONE], 32, 8)?;
let QpCertificate::Optimal { solution, objective, dual, .. } = result.certificate
    else { panic!("expected a minimum") };
assert_eq!(solution, [Q::new(1, 2)?, Q::new(1, 2)?]);
assert_eq!(objective, Q::new(-5, 2)?);
assert_eq!(dual, [Q::new(3, 2)?]);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

The solver requires a symmetric positive definite H. It checks symmetry
and positive LDLᵀ pivots exactly before checking feasibility. Asymmetric,
singular semidefinite and indefinite costs are errors. Order zero is
allowed. The linear solver above checks feasibility with zero objective.
Infeasible problems return its normalized multipliers without testing any
active sets. On a nonempty feasible region the cost is coercive and
strictly convex, so there is one minimizer even on an unbounded region.

For a minimum, the solver verifies the Karush–Kuhn–Tucker conditions from
the original data. It checks that x, s = b − Ax, the multipliers y and
z = Hx + c + Aᵀy are all nonnegative, yᵀs = zᵀx = 0 and the objective
equals the dual value −½xᵀHx − bᵀy. The multipliers can be nonunique.

At the minimum the negative gradient belongs to the cone generated by
the active rows of A and −I. If a nonnegative representation uses
dependent rows, subtract a dependence scaled to make one positive
multiplier zero while keeping all others nonnegative. Repeat to obtain
at most n independent rows. For each candidate subset with normals G
and bounds h, solve G H⁻¹ Gᵀλ = Gx₀ − h where Hx₀ = −c. The coefficient
matrix is positive definite exactly for independent rows. Skipping
singular subsets therefore preserves a witness even for duplicate
constraints. The candidate point is x₀ − H⁻¹Gᵀλ.

For m ≤ 10 rows and n ≤ 6 columns, the solver accepts budgets up to
4096 feasibility pivots and 16,384 subsets. `pivots` and `active_sets`
count work separately. Subsets of the m+n rows, A before −I, are tried
by size then lexicographically. The empty set costs one attempt, as
does each singular subset. The full search through size n takes at most
14,893 attempts. A zero subset budget still permits an infeasibility
certificate. Exhaustion is an error. The 512-bit input and 8192-bit
reduced component limits above apply throughout.

Beyond the linear solve, preparing all pairwise products of constraint
normals under H⁻¹ takes O((m+n)²(n+1)) rational operations. Each attempt
uses O((n+1)³ + m(n+1)) operations. Storage is O((m+n+1)²) ratios.
These counts exclude the cost of arithmetic on growing integers.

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

### Complex interval determinants

Use `VerifiedComplexDeterminant` for ndarray and nalgebra matrices of
`Complex<Interval<Decimal>>`. Each entry ranges independently over a
Cartesian rectangle. The two returned intervals enclose the real and
imaginary parts of every admissible determinant. If either interval
excludes zero, every matrix in the family is nonsingular. A box
containing the origin may be inconclusive.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::{Complex, Decimal, Interval};
use numkit_arrays::VerifiedComplexDeterminant;

let zero = Interval::singleton(Decimal::ZERO)?;
let one = Interval::singleton(Decimal::ONE)?;
let re = Interval::new(Decimal::ONE, Decimal::from(2))?;
let z = Complex::new(re, one.clone());
let i = Complex::new(zero.clone(), one);
let off = Complex::new(zero.clone(), zero);
let a = arr2(&[[z, off.clone()], [off, i]]);
let det = a.verified_complex_determinant(12)?;
// (x+i)i = −1 + xi for x in [1,2].
assert_eq!(det.re, Interval::singleton(-Decimal::ONE)?);
assert_eq!(det.im, Interval::new(Decimal::ONE, Decimal::from(2))?);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

The algorithm uses the same limits, extra precision and elimination
identity as the real determinant. To select a pivot, take the larger
of the two component distances from zero. This lower bound on the
modulus is positive even for a purely imaginary nonzero pivot. Each
quotient uses `z conj(w) / |w|²`, enclosing the denominator by adding
the interval squares of the two axes. Division requires the resulting
lower bound to stay positive. Ordinary complex products use two
directed fused multiply-adds for each component.

The minor expansion needs no changes to its signs or column order.
For a larger block with no safe pivot, the complex Hadamard bound
uses the squared modulus of each entry in the row norm. A modulus
bound M gives the square [−M,M] on both axes. The [tests](tests/complex_determinant.rs)
check all 262,144 corners of a three-by-three matrix with two uncertain
axes per entry and compare five-by-five examples with exact Gaussian
integer sums over all 120 permutations.

## Verified rectangular pseudoinverses

`VerifiedPseudoinverse` accepts independent `Interval<Decimal>` entries on
ndarray or nalgebra. A certificate proves full rank for the entire family
and encloses every Moore–Penrose inverse A⁺. The owned column-major output
exchanges the input axes, including any empty axis.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::{Decimal as D, Interval, Rational as Q};
use numkit_arrays::{Verification, VerifiedPseudoinverse};

// Each column [1, t]ᵀ has pseudoinverse [1, t] / (1 + t²).
let t = Interval::new(D::new(-5, 1), D::new(5, 1))?;
let a = arr2(&[[Interval::singleton(D::ONE)?], [t]]);
let Verification::Certified { bounds, defect, radius } =
    a.verified_pseudoinverse(3)? else { panic!("expected full rank") };
assert_eq!(bounds.dim(), (1, 2));
assert_eq!(defect, Q::new(1, 4)?);
assert_eq!(radius, Q::new(2, 3)?);
assert_eq!(bounds[(0, 1)].as_bounds(), (&D::new(-667, 3), &D::new(667, 3)));
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Transpose wide inputs so that B = M + Δ has at least as many rows as
columns. M is its exact midpoint and |Δ| ≤ E entrywise. Here `Verification`
concerns the square normal matrix BᵀB. If MᵀM is singular the midpoint
lacks full rank and the result is `SingularMidpoint`. Otherwise form
R = (MᵀM)⁻¹ and P = RMᵀ. The iteration matrix satisfies

```text
H = R BᵀB − I = P Δ + R Δᵀ B
|H| ≤ D = |P| E + |R| Eᵀ (|M| + E).
```

The defect q is the largest row sum of D. If q < 1, I + H is invertible
for all allowed entries, so B has full column rank. A larger or equal
defect gives `Unresolved`, even for some families of full rank. For example,
extending t to [−1, 1] above gives q = 1. The method makes no enclosure
claim for families with changing rank.

For column j, let p = P eⱼ and y = B⁺ eⱼ − p. The normal equations give

```text
(I + H) y = R Δᵀ (eⱼ − M p − Δ p) − P Δ p
|(I + H) y| ≤ h = |P| w + |R| Eᵀ (|eⱼ − M p| + w),    w = E |p|.
```

Thus ‖y‖∞ ≤ rⱼ = max(h)/(1 − q). Substitution gives the component bounds
|yᵢ| ≤ hᵢ + rⱼ rowsumᵢ(D). The exact `radius` is the largest rⱼ before
rounding. Transposing back preserves the largest absolute entrywise
error. Only the final endpoints round, outward at the requested precision.
Increasing that precision cannot change the rank decision.

The longer axis is limited to 32 and the shorter to 16. Precision must
lie in 1..=4096. Nonzero endpoints require at most 1,024 digits, adjusted
exponent below 1,024 and scale at most 1,024. For an oriented m × n input
with n positive, the work is O(m² n) rational operations with O(m n)
stored rationals. The size of the exact intermediates can grow.

### Complex rectangular families

`VerifiedComplexPseudoinverse` accepts `Complex<Interval<Decimal>>` entries,
with axes up to 16 × 8 in either orientation. Endpoint and precision limits
match the real method. The defect uses the induced infinity norm after
interleaving the real and imaginary coordinates. The radius bounds each
coordinate of the displacement separately. A missing midpoint pivot
reports the corresponding complex column of the oriented normal matrix.

```rust
# #[cfg(feature = "nalgebra")] {
use nalgebra::SMatrix;
use numkit::{Complex, Decimal as D, Interval, Rational as Q};
use numkit_arrays::{Verification, VerifiedComplexPseudoinverse};

let zero = Interval::singleton(D::ZERO)?;
let one = Interval::singleton(D::ONE)?;
let a = SMatrix::<_, 1, 2>::from_row_slice(&[
    Complex::new(one.clone(), zero.clone()), Complex::new(zero, one)
]);
let Verification::Certified { bounds, radius, .. } =
    a.verified_complex_pseudoinverse(8)? else { panic!("expected full rank") };
assert_eq!(radius, Q::ZERO);
assert_eq!(bounds[(1, 0)].im, Interval::singleton(D::new(-5, 1))?);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Replace a + ib by the real block [[a, −b], [b, a]]. This representation
preserves products and sends the complex adjoint to the real transpose.
Consequently the four Moore–Penrose identities for A and A⁺ hold for
their real block matrices, so the real pseudoinverse has exactly these
blocks. Returning only the first column of each block recovers both
complex coordinates. For wide inputs the internal transpose corresponds
to Aᴴ, hence the normal matrix is AAᴴ. The contraction test permits the
repeated block entries to vary independently. Every allowed complex
matrix belongs to this larger real family. The enlargement can weaken
the certificate or leave full rank unresolved.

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

The [longley](examples/longley.rs) example fits a regression with nearly
collinear columns by solving its normal equations exactly. Every coefficient
and standard error matches the 15 digits certified by NIST. Solving the same
equations in `f64` leaves about eight correct digits.

```sh
cargo run --locked --features nalgebra --example longley
```

## Exact rank factorization and nullspace

For an m × n matrix A of `Rational` entries, use `ExactRankFactorization`
on ndarray or nalgebra. The result gives rank r, the original pivot
columns C in increasing column order, and coordinates F such that
A = C F. Both factors are owned and column-major. To obtain a basis
for all solutions of Ax = 0, call `right_nullspace()` on the factors.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::Rational as Q;
use numkit_arrays::ExactRankFactorization;

let a = arr2(&[[1, 3, 0], [2, 6, 1]]).mapv(Q::from_integer);
let f = a.exact_rank_factorization()?;
assert_eq!(f.rank(), 2);
assert_eq!(f.pivot_columns(), &[0, 2]);
assert_eq!(f.columns(), &arr2(&[[1, 0], [2, 1]]).mapv(Q::from_integer));
assert_eq!(f.coordinates(), &arr2(&[[1, 3, 0], [0, 0, 1]]).mapv(Q::from_integer));
assert_eq!(f.right_nullspace()?, arr2(&[[-3], [1], [0]]).mapv(Q::from_integer));
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Exact row reduction searches columns left to right, selecting the first
available nonzero pivot in each. The nonzero rows of the reduced row
echelon form are F. The same row operations transform C into an identity
above zero rows, so C F and A reduce to the same matrix. Inverting these
row operations proves A = C F and the independence of the pivot columns.

Each basis vector sets one free coordinate to one and the remaining free
coordinates to zero. Its pivot coordinates are the negatives of the
corresponding column of F. This gives n − r independent solutions and
every solution is determined by its free coordinates. The basis is the
n × n identity for zero rank, including zero rows. Full column rank gives
an n × 0 result.

Nonempty inputs take O(m n (r + 1)) rational operations and O(m n)
stored entries. Bit lengths can grow. The optional basis separately
requires n (n − r) entries, which can greatly exceed the input size.
Unrepresentable shapes and failed reservations return
`SolveError::Capacity`. The factors remain available if the basis fails.

## Decimal QR and least squares

Import `DecimalQr` for a thin QR decomposition of a rectangular matrix of
`Decimal` values. Strided views are supported. For m rows, n columns and
k = min(m, n), the owned factors have shapes m × k and k × n, including
when k is zero. The columns of Q are approximately orthonormal and R is
upper trapezoidal.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::{arr1, arr2};
use numkit::{Context, Decimal};
use numkit_arrays::DecimalQr;

// Fit y = intercept + slope x through three measurements.
let a = arr2(&[[1, 0], [1, 1], [1, 2]]).mapv(Decimal::from);
let b = arr1(&[1, 2, 2]).mapv(Decimal::from);
let mut cx = Context::new(24)?;
let qr = a.decimal_qr(&mut cx)?;
let x = qr.least_squares(&b, &Decimal::new(1, 20), &mut cx)?;
// Report fewer digits than the working precision.
let mut report = Context::new(12)?;
assert_eq!(report.round(&x[0]), Decimal::new(116666666667, 11));
assert_eq!(report.round(&x[1]), Decimal::new(5, 1));
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

The factorization applies unpivoted Householder reflections. Each new
diagonal has the opposite sign to the leading entry of the active column
to avoid cancellation when building the reflector. Columns already zero
below the diagonal need no reflection. Each projection accumulates exact
decimal products and the updates use fused multiply-add. Applying the
reflectors in reverse to the first k columns of the identity gives Q.
Working arithmetic uses 12 extra digits, half-even rounding and wide
exponent bounds. Both factors are rounded into the caller's context.
This takes O(m n k) arithmetic and O(m n) storage for nonempty inputs.

Reuse the returned factors with a column vector b for square or tall
systems of full column rank. The solve computes R x = Qᵀ b by back
substitution. Each row accumulates both the projection and the known
solution terms in one exact dot product. The residual and division
each round in the supplied solve context. Supply a nonnegative absolute
cutoff in the units of R. A diagonal magnitude at or below this cutoff
returns `QrError::SmallDiagonal`. Zero detects only zeros in the stored
factors. Rounding can leave tiny nonzero diagonals even for dependent
columns. The algorithm provides approximate results without certifying
rank or accuracy. Check residuals and use higher precision for sensitive
systems.

Each dimension is limited to 64 and context precision to 1,024. Nonzero
inputs, including the cutoff, must have at most 1,024 digits and absolute
adjusted exponent at most 1,024. Intermediate and output values have an
absolute adjusted exponent limit of 8,192. Dot products are limited to a
span of 32,768 decimal places. Zeros are normalized. Nonfinite inputs,
underflow and overflow fail the operation. New status flags, including
those from working arithmetic, accumulate in the caller's context and
traps remain deferred.

## Verified condition numbers

Use `VerifiedCondition::verified_condition` for a matrix of
`Interval<Decimal>` or `VerifiedComplexCondition::verified_complex_condition`
for a matrix of `Complex<Interval<Decimal>>`. Both ndarray and nalgebra
return an exact rational certificate for the entire input family.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::{Decimal as D, Interval, Rational as Q};
use numkit_arrays::{ConditionVerification, VerifiedCondition};

let one = Interval::singleton(D::ONE)?;
let zero = Interval::singleton(D::ZERO)?;
let r = D::new(25, 2);
let a = arr2(&[
    [one.clone(), Interval::new(-&r, r)?],
    [zero, one],
]);
let ConditionVerification::Certified(c) = a.verified_condition()? else {
    panic!("the contraction bound is 1/4");
};
assert_eq!(c.defect, Q::new(1, 4)?);
assert_eq!(c.lower, Q::ONE);
assert_eq!(c.upper, Q::new(5, 3)?);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

The induced infinity norm is the largest absolute row sum. Complex
matrices use interleaved real coordinates, replacing each `a + ib`
by `[[a, −b], [b, a]]`. The vector norm is the largest absolute real
or imaginary coordinate, so each complex entry contributes |a| + |b|
to its row sum. For instance, the scalar matrix [1+i] has condition
number two in this norm.

Write M for the midpoint and E for the entrywise radius. Invert M
exactly once to obtain R. Let q = ‖|R| E‖∞, using entrywise absolute
values. For each admissible A, write RA = I + F. Since ‖F‖∞ ≤ q,
when q < 1 the Neumann series gives ‖(I + F)⁻¹‖∞ ≤ 1/(1−q).
Using A⁻¹ = (I + F)⁻¹ R and R = (I + F) A⁻¹ yields

`‖R‖∞/(1+q) ≤ ‖A⁻¹‖∞ ≤ ‖R‖∞/(1−q)`.

Take L and U as the largest row sums of minimum and maximum absolute
entries respectively. Then L ≤ ‖A‖∞ ≤ U. The certificate includes L,
U, ‖R‖∞ and q along with the bounds

`max(1, L ‖R‖∞/(1+q)) ≤ κ∞(A) ≤ U ‖R‖∞/(1−q)`.

These bounds coincide on nonsingular point matrices. The general
interval can be wider than the set of attainable condition numbers.
`Unresolved { defect }` means q ≥ 1 and leaves invertibility undecided.
`SingularMidpoint { column }` identifies one singular matrix without
classifying the remaining members. Both outcomes omit a finite uniform
bound. No decimal working precision or endpoint rounding is needed.

Orders run from 1 to 32 for real matrices and 1 to 16 for complex.
Use the endpoint limits of [verified solves](#verified-interval-linear-systems).
Elimination requires cubic rational work and quadratic storage in the
real order. Bounding both norms adds quadratic work. Rational operands
can grow during elimination. The [tests](tests/condition.rs) compare
exact adjugate inverses at 16 real and 256 complex corners, including
point equality, strict contraction, singular midpoints and ill-conditioned
examples.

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

### Verify a supplied approximation

Use `VerifiedCorrection` with independent interval entries for A and b
and finite Decimal entries for a point preconditioner R and an
approximation y. You can reuse the output of another solver. The
verifier checks R and y directly without factoring the midpoint.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::{arr1, arr2};
use numkit::{Decimal as D, Interval, Rational};
use numkit_arrays::{CorrectionVerification, VerifiedCorrection};

let a = arr2(&[[Interval::new(D::from(3), D::from(5))?]]);
let b = arr1(&[Interval::singleton(D::ONE)?]);
let r = arr2(&[[D::new(2, 1)]]);
let y = arr1(&[D::new(25, 2)]);
let CorrectionVerification::Certified { bounds, radius, evidence } =
    a.verified_correction(&b, &r, &y, 4)? else {
    panic!("the supplied iteration contracts");
};
assert_eq!(evidence.defect(), Rational::new(2, 5)?);
assert_eq!(evidence.residual_norm(), Rational::new(1, 20)?);
assert_eq!(radius, Rational::new(1, 12)?);
assert_eq!(bounds[0].to_string(), "[0.1666, 0.3334]");
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

With the same midpoint and radius notation as above, the verifier
returns two exact rational bounds in `CorrectionEvidence`.

```text
|I − RA|     ≤ B = |I − RM| + |R|Δ
|R(b − Ay)| ≤ z = |R(c − My)| + |R|(δ + Δ|y|)
```

Absolute values are entrywise. The `comparison` field contains B by
rows and `residual` contains z. Let g be the row sums of B and let
q = max(g). For q < 1, the matrix RA is invertible by the Neumann
series, so both square factors are invertible. For any admissible
solution x, the error e = x − y satisfies e = R(b − Ay) + (I − RA)e.
Hence ‖e‖∞ ≤ ρ = max(z)/(1−q). Substitution gives the tighter bound
|eᵢ| ≤ zᵢ + gᵢρ. The solver rounds yᵢ ± (zᵢ + gᵢρ) outward only at
the end. The reported `radius` is ρ before decimal rounding.

At q ≥ 1, `Unresolved` returns the same evidence and leaves the
solution error undecided. Even A = I with the exact solution fails
this test when R = 2I. A zero residual cannot replace contraction.

The order limit is 32 and precision is 1 through 4,096. Nonzero
endpoints and point inputs require at most 1,024 coefficient digits,
adjusted exponent below 1,024 and scale at most 1,024. The verifier
uses O(n³) rational operations and O(n²) storage. Bit costs depend
on the inputs. The [tests](tests/correction.rs) compare B, z and
solution bounds with all 64 corners of a nonsymmetric family. They
also check exact cancellation and q within 10⁻⁹⁰ of one on either side.

### Verify a supplied complex approximation

Use `VerifiedComplexCorrection` with rectangular entries for A and b
and point `Complex<Decimal>` entries for R and y. The order limit is
16. Other input and work limits match the real verifier.

```rust
# #[cfg(feature = "nalgebra")] {
use nalgebra::{Matrix1, Vector1};
use numkit::{Complex, Decimal as D, Interval, Rational};
use numkit_arrays::{CorrectionVerification, VerifiedComplexCorrection};

let a = Matrix1::new(Complex::new(
    Interval::new(D::new(9, 1), D::new(11, 1))?,
    Interval::new(D::new(-12, 1), D::new(-8, 1))?,
));
let b = Vector1::new(Complex::new(
    Interval::singleton(D::from(2))?, Interval::singleton(D::ZERO)?,
));
let r = Matrix1::new(Complex::new(D::new(5, 1), D::new(5, 1)));
let y = Vector1::new(Complex::new(D::ONE, D::ONE));
let CorrectionVerification::Certified { radius, evidence, .. } =
    a.verified_complex_correction(&b, &r, &y, 4)? else {
    panic!("the supplied complex iteration contracts");
};
assert_eq!(evidence.defect(), Rational::new(3, 10)?);
assert_eq!(evidence.residual, [Rational::new(1, 5)?, Rational::new(1, 10)?]);
assert_eq!(radius, Rational::new(2, 7)?);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

The evidence uses 2n real coordinates in the order Re x₀, Im x₀,
Re x₁, Im x₁, and so on. A scalar u + iv acts by the real block
`[[u, −v], [v, u]]`. For each rectangular entry of I − RA, take
the largest absolute real and imaginary projections U and V. Its
comparison block is `[[U, V], [V, U]]`. The real contraction argument
above applies to this B. The infinity norm is the largest absolute
coordinate, so ρ bounds each real and imaginary error separately.
A complex error of 1+i has coordinate norm 1 and modulus √2.

For a point multiplier u + iv, a rectangle with half-widths h and k
contributes half-widths |u|h + |v|k and |v|h + |u|k. Apply this rule
to each independent uncertainty in the residual R(b − Ay). The
coefficient of bₖ in row i is Rᵢₖ and that of Aₖⱼ is −Rᵢₖ yⱼ.
Combine the signed complex factors exactly before taking absolute
values. Add these half-widths to the absolute coordinates of R(c − My).

In the example, Ry = i. The coefficient uncertainty rotates through
a quarter turn, swapping its two half-widths. Treating both copies
of each axis in the real block as independent would increase ρ from
2/7 to 3/7. The [tests](tests/complex_correction.rs) verify this
difference, all 128 corners of a two-equation family, repeated input
coordinates and contraction thresholds within 10⁻⁹⁰ of one.

### Check a supplied error box

Use `VerifiedCorrectionBox` with the same A, b, R and y as
`VerifiedCorrection`. Supply a positive vector X of absolute error
limits. For example, a row sum of 1.5 prevents a uniform certificate
here. Separate test radii of 2 and 1 suffice.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::{arr1, arr2};
use numkit::{Decimal as D, Interval, Rational};
use numkit_arrays::VerifiedCorrectionBox;

let a = arr2(&[
    [Interval::singleton(D::ONE)?, Interval::singleton(D::new(-15, 1))?],
    [Interval::singleton(D::new(2, 1))?, Interval::singleton(D::ONE)?],
]);
let b = arr1(&[
    Interval::new(D::new(38, 1), D::new(42, 1))?,
    Interval::new(D::new(-21, 1), D::new(-15, 1))?,
]);
let r = arr2(&[[D::ONE, D::ZERO], [D::ZERO, D::ONE]]);
let y = arr1(&[D::ONE, D::from(-2)]);
let test = a.verified_correction_box(&b, &r, &y, &[D::from(2), D::ONE], 2)?;
assert_eq!(test.evidence.defect(), Rational::new(3, 2)?);
assert_eq!(test.image_radii, [Rational::new(17, 10)?, Rational::new(7, 10)?]);
assert_eq!(test.bounds.unwrap()[0].to_string(), "[-0.7, 2.7]");
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

The exact comparison matrix B and residual bound z are the same as
in the uniform check. For |e| ≤ X, the next error
`R(b − Ay) + (I − RA)e` has absolute coordinates bounded by G = z + B X.
Require Gᵢ < Xᵢ on every axis. The iteration then maps the closed box
into itself and contracts in the weighted norm maxᵢ |eᵢ| / Xᵢ because
each (B X)ᵢ / Xᵢ ≤ Gᵢ / Xᵢ < 1. The unique fixed point lies in the
image box. As above, contraction implies that both A and R are
invertible. Return y ± G rounded outward. A rounded endpoint can
fall outside y ± X even though the exact inclusion is strict.

`VerifiedComplexCorrectionBox` uses the complex residual above and
accepts two radii per coordinate in real, imaginary order. Each
method returns X, G and the exact evidence. The `bounds` field is
`None` when any axis fails, including equality. That leaves the
solution undecided. The radii must be finite and positive and meet
the corresponding point input limits. The inclusion test adds O(n²)
rational operations to the evidence calculation. The [tests](tests/correction_box.rs)
cover exact contact, nearby inputs, signed corners and singular cases.

### Componentwise verification

Use `VerifiedComponentSolve` if the uniform contraction test fails or
the coordinates have very different scales. This optional method
retains separate bounds throughout verification. It returns the
midpoint solution, a strict inclusion certificate and a tighter
solution box. The ordinary `verified_solve` keeps its existing cost.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::{arr1, arr2};
use numkit::{Decimal, Interval, Rational};
use numkit_arrays::{ComponentVerification, VerifiedComponentSolve, Verification, VerifiedSolve};

let one = Interval::singleton(Decimal::ONE)?;
let two = Interval::singleton(Decimal::from(2))?;
let large = Interval::new(Decimal::from(-2), Decimal::from(2))?;
let small = Interval::new(Decimal::new(-125, 3), Decimal::new(125, 3))?;
let a = arr2(&[[one.clone(), large], [small, one.clone()]]);
let b = arr1(&[one, two]);
assert!(matches!(a.verified_solve(&b, 8)?, Verification::Unresolved { .. }));
let ComponentVerification::Certified { certificate, bounds } =
    a.verified_component_solve(&b, 8)? else {
    panic!("the comparison system contracts");
};
assert_eq!(certificate.radii, [Rational::new(17, 3)?, Rational::new(5, 6)?]);
assert!(!bounds[1].contains_zero());
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

With the same midpoint solution x and residual bound z as above, let
B = |R|Δ. In the example, the maximum row sum of B is two, but B²
is the identity divided by four. A different scale on each axis
allows a strict contraction.

For a nonnegative vector X, the error map sends the box x ± X into
x ± (z + B X). Solve `(I − B) X = z + 1` over the rationals, where
1 is the vector of ones. Verify that every Xᵢ is positive and every
component of `image_radii = z + B X` is strictly less than the
corresponding `test_radii = X`. Then B X < X, so T is a contraction
in the weighted norm maxᵢ |vᵢ|/Xᵢ. Every admissible system has a
unique solution. A singular comparison system or failed inclusion
returns `ComponentVerification::Unresolved`. A singular midpoint
still supplies a witness of singularity in the original family.

The added unit is only for the strict test. Using the same inverse,
solve `(I − B) r = z` and verify r ≥ 0 and z + B r = r. The box x ± r
maps into itself and contains the unique fixed point. Only these
tighter bounds are rounded outward. When the uniform test also
succeeds, its constant vector ρ bounds z + B(ρ1) componentwise.
Iteration from ρ1 decreases to r, so the componentwise result fits
inside the ordinary solver's bounds at equal precision.

The real solver's shape and input limits apply. This method adds a
matrix product and up to one more exact inverse. It takes O(n³)
rational operations and O(n²) rational entries. A point matrix skips
both extra operations. Large rational numerators and denominators
can still increase memory and time. The [tests](tests/verified_component.rs)
compare both methods on exact solutions over a 729-system grid, on
a badly scaled system and on families with no strict inclusion.

### Full-order cycle example

Run the [verified cycles example](examples/verified_cycles.rs) from
`integrations/arrays` to reproduce the [24 results](examples/data/verified_cycles.csv).

```sh
cargo run --locked --features nalgebra --example verified_cycles
cargo test --locked --features nalgebra --example verified_cycles
```

The real example uses 32 equations and the complex one uses 16.
Let P shift coordinates cyclically, with `(P x)[k] = x[(k+1) mod n]`
and k starting at zero. Use A = (I + diag(u) P) D, where D is the identity for
the real system and Dₖₖ = iᵏ for the complex system. The right-hand
side is the last unit vector. Each uₖ varies independently in [−hₖ,hₖ].
Set hₖ = 2 except for the final h = (1−ε) / 2ⁿ⁻¹. Then the uniform
defect is two. The comparison matrix B shifts coordinates cyclically
with factors hₖ, swapping axes in the complex case. Thus Bⁿ = (1−ε) I.

For ε > 0 the componentwise test succeeds. Taking uₖ = −hₖ gives the
exact witness w = D x with wₖ = 2ⁿ⁻¹⁻ᵏ / ε. The example checks every
equation over the rationals. This witness reaches an exact bound on
each active axis before rounding. For the complex solution the sequence
is upper real, lower imaginary, lower real, upper imaginary and then
repeats. The other axis stays at zero. The final active coordinate is
real for order 32 and imaginary for order 16. It reaches 1/ε, with
midpoint 1 and radius 1/ε − 1. All earlier active coordinates have
midpoint zero and radius wₖ.

The CSV gives relative excess (rounded upper bound − witness) / witness
for the first and last active coordinates. The exact certificate is
identical at 3 and 34 digits, and the 34-digit enclosure fits inside
the 3-digit enclosure. At ε = 10⁻⁵⁰ the first relative excess at three
digits is about 0.00117 for the real system and 0.000977 for the complex
system. Both vanish at 34 digits. At ε = 3 × 10⁻⁵⁰ the final relative
excess in both systems falls from 0.002 to 2 × 10⁻³⁴.

For ε = 0 or −10⁻⁵⁰ the example checks a nonzero null vector of an
admissible matrix by taking the final edge equal to −1 / 2ⁿ⁻¹.
Both tests return `Unresolved`. The midpoint itself is still invertible.

### Inverse matrices

Use `VerifiedInverse` to enclose every entry of A⁻¹ in one call. An
ndarray input produces an owned column-major `Array2` and a nalgebra
input produces a `DMatrix`. Logical coordinates are preserved for
strided input views. `SingularMidpoint` and `Unresolved` have the same
meaning as for `VerifiedSolve`.

```rust
# #[cfg(feature = "nalgebra")] {
use nalgebra::Matrix2;
use numkit::{Decimal, Interval, Rational};
use numkit_arrays::{Verification, VerifiedInverse};

let zero = Interval::singleton(Decimal::ZERO)?;
let a = Matrix2::new(
    Interval::new(Decimal::from(3), Decimal::from(5))?, zero.clone(),
    zero, Interval::singleton(Decimal::from(-3))?,
);
let Verification::Certified { bounds, defect, radius } = a.verified_inverse(4)? else {
    panic!("diagonal family has a strict contraction");
};
assert_eq!(defect, Rational::new(1, 4)?);
assert_eq!(radius, Rational::new(1, 12)?);
assert_eq!(bounds[(0, 0)].to_string(), "[0.1666, 0.3334]");
assert_eq!(bounds[(1, 1)].to_string(), "[-0.3334, -0.3333]");
assert!(bounds[(0, 1)].is_singleton());
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Apply the contraction argument above to every column of the identity.
The midpoint inverse R and the bound q are shared across columns, so
one elimination suffices. In column j the center is column j of R
and the right-hand side has zero uncertainty. Compute z and ρ for
that column alone, then round the component bounds outward. Every
admissible inverse lies in the resulting entrywise intervals. Entries
may be correlated. The reported `radius` is the largest column ρ,
which bounds the largest absolute entrywise displacement from R.
A matrix infinity norm would instead sum absolute values across rows.

The [inverse tests](tests/verified_inverse.rs) use explicit cofactors
at all 512 corners of a three-by-three family, comparing rational
entries with both adapters at 1, 9 and 48 significant digits. They
also exercise an exact pivot of 10⁻¹⁰²⁴, a defect just below one,
and a family with determinant one that fails the contraction test.

### Limits for both operations

The order is limited to 32 and the output precision to 1 through 4096
significant digits. Every nonzero endpoint must have at most 1024
coefficient digits, adjusted exponent below 1024 and scale at most
1024. These limits bound powers of ten before exact conversion.
The cost is O(n³) rational operations and O(n²) rational entries.
Large intermediate integers can still make a small system expensive.
The empty system returns empty bounds with both diagnostics zero.

## Verified complex linear systems

Use `VerifiedComplexSolve` and `VerifiedComplexInverse` for independent
Cartesian rectangles of type `Complex<Interval<Decimal>>`. The output
encloses both coordinates of every solution or inverse entry. A single
exact elimination serves all columns of an inverse.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::{arr1, arr2};
use numkit::{Complex, Decimal, Interval, Rational};
use numkit_arrays::{Verification, VerifiedComplexSolve};

let zero = Interval::singleton(Decimal::ZERO)?;
let y = Interval::new(Decimal::from(2), Decimal::from(4))?;
let a = arr2(&[[Complex::new(zero.clone(), y)]]);
let b = arr1(&[Complex::new(Interval::singleton(Decimal::ONE)?, zero)]);
let Verification::Certified { bounds, defect, radius } = a.verified_complex_solve(&b, 4)? else {
    panic!("the imaginary coefficient stays away from zero");
};
assert_eq!(defect, Rational::new(1, 3)?);
assert_eq!(radius, Rational::new(1, 6)?);
assert!(bounds[0].re.contains_zero());
assert_eq!(bounds[0].im.as_bounds(), (&Decimal::new(-5, 1), &Decimal::new(-1666, 4)));
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Replace each entry `a + bi` by the real block `[[a, −b], [b, a]]` and
interleave real and imaginary coordinates. Every admissible complex
system has a real representation in this family. Treating the copies
of each interval independently can widen the bound or leave the test
unresolved. The midpoint has exactly the block structure, so a singular
real midpoint also witnesses a singular complex matrix. A missing pivot
reports the original complex column index.

The order limit is 16 complex equations, or 32 real equations. The real
solver's precision and endpoint limits apply to each axis. The defect
and radius use the maximum absolute **coordinate** over both axes.
To bound displacement in complex modulus before decimal rounding,
multiply the reported radius by √2. For an inverse the reported radius
is the maximum over columns.

[Exact corner checks](tests/verified_complex.rs) compare both adapters
with Cramer's rule and the adjugate over Gaussian integers, covering
4,096 systems and 256 matrices at two output precisions.

### Componentwise complex verification

Use `VerifiedComplexComponentSolve` to verify strict inclusion in each
real and imaginary coordinate separately. It uses the same real block
system and input limits as `VerifiedComplexSolve`, then applies the
[componentwise test](#componentwise-verification) to its 2n coordinates.
Each exact certificate vector places the real and imaginary parts of
component k at indices 2k and 2k+1. The radii bound coordinate errors
before decimal rounding. The output rectangles also include outward
rounding at the requested precision.

For example, take A = [[i, u], [iv, 1]], with |u| ≤ 2 and |v| ≤ 1/8,
and b = [i, 2]. The maximum row sum of the comparison matrix B is two,
so the uniform test cannot conclude. But B² = I/4, and the weighted
test succeeds.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::{arr1, arr2};
use numkit::{Complex, Decimal, Interval, Rational};
use numkit_arrays::{ComponentVerification, VerifiedComplexComponentSolve};

let zero = Interval::singleton(Decimal::ZERO)?;
let one = Interval::singleton(Decimal::ONE)?;
let i = Complex::new(zero.clone(), one.clone());
let u = Interval::new(Decimal::from(-2), Decimal::from(2))?;
let v = Interval::new(Decimal::new(-125, 3), Decimal::new(125, 3))?;
let a = arr2(&[
    [i.clone(), Complex::new(u, zero.clone())],
    [Complex::new(zero.clone(), v), Complex::new(one, zero.clone())],
]);
let b = arr1(&[i, Complex::new(Interval::singleton(Decimal::from(2))?, zero)]);
let ComponentVerification::Certified { certificate, .. } =
    a.verified_complex_component_solve(&b, 12)? else {
    panic!("the weighted comparison contracts");
};
assert_eq!(certificate.radii, [
    Rational::new(1, 3)?, Rational::new(16, 3)?,
    Rational::new(2, 3)?, Rational::new(1, 6)?,
]);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

The [exact grid test](tests/verified_complex_component.rs) checks both
complex residuals over integers for 1,105 choices of u and v. It verifies
the strict inclusion and tightened radii independently. Each radius is
attained at two grid points. The [corner tests](tests/verified_complex.rs)
also check containment in the uniform enclosure when both tests succeed.
The comparison step adds up to one more exact inverse of order 2n.
Treating repeated block entries independently can still leave a regular
complex family unresolved.

### Componentwise inverse bounds

Use `VerifiedComponentInverse` for real intervals and
`VerifiedComplexComponentInverse` for complex rectangles. Both return
`ComponentInverseVerification`. A certified result holds a column-major
matrix of outward-rounded bounds and one exact `ComponentCertificate`
per original column. Each certificate has the same coordinate order as
the corresponding componentwise solve. The real order limit is 32 and
the complex limit is 16. The precision and endpoint limits above apply.

```rust
# #[cfg(feature = "nalgebra")] {
use nalgebra::Matrix2;
use numkit::{Decimal, Interval, Rational};
use numkit_arrays::{ComponentInverseVerification, VerifiedComponentInverse};

let one = Interval::singleton(Decimal::ONE)?;
let u = Interval::new(Decimal::from(-2), Decimal::from(2))?;
let v = Interval::new(Decimal::new(-125, 3), Decimal::new(125, 3))?;
let a = Matrix2::new(one.clone(), u, v, one);
let ComponentInverseVerification::Certified { columns, .. } =
    a.verified_component_inverse(12)? else {
    panic!("the comparison contracts with suitable weights");
};
assert_eq!(columns[0].radii, [Rational::new(1, 3)?, Rational::new(1, 6)?]);
assert_eq!(columns[1].radii, [Rational::new(8, 3)?, Rational::new(1, 3)?]);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Compute the midpoint inverse R once and form B = |R|Δ. Invert I−B
once, skipping this step if B = 0. For column j the exact right-hand
side gives center y = R eⱼ and residual bound z = B|y|. For a complex
inverse use real block column 2j, since the identity right-hand side
has imaginary part zero. Verify the strict inclusion and tightened
radii separately for each column. This costs O(n³) rational operations
with O(n²) rational entries, including the certificates.

A singular midpoint identifies the original column without a pivot.
A singular comparison matrix or failed strict inclusion returns
`Unresolved` for the whole inverse, including when a particular
residual vanishes. The [comparison tests](tests/verified_component_inverse.rs)
check these cases, the exact proof equations, and equality with separate
solves. [Real cofactor tests](tests/verified_inverse.rs) and
[complex adjugate tests](tests/verified_complex.rs) check containment
at 512 and 256 corners respectively.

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
eigenvectors, particularly for clustered eigenvalues. To certify the
eigenvalues, use the interval method below.

### Verified ordered eigenvalues

`VerifiedSymmetricEigenvalues` accepts a matrix of `Interval<Decimal>`
with equal intervals in transposed positions. Choose one value per
upper triangle entry and reflect it across the diagonal. The certificate
covers **all such symmetric matrices**. Assigning different values to
the two positions can destroy symmetry and invalidates the guarantee.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::{Decimal, Interval};
use numkit_arrays::{EigenvalueVerification, VerifiedSymmetricEigenvalues};

// Diagonal 2, common off-diagonal entry in [−2, 0].
let two = Decimal::from(2);
let a = Interval::singleton(two.clone())?;
let b = Interval::new(-&two, Decimal::ZERO)?;
let matrix = arr2(&[[a.clone(), b.clone()], [b, a]]);
let report = matrix.verified_symmetric_eigenvalues(&Decimal::ZERO, 1, 24)?;
let EigenvalueVerification::Certified { values, input_radius, .. } = report else {
    panic!("orthogonality bound too large");
};
assert_eq!(input_radius, Decimal::ONE);
assert!(values[0].encloses(Interval::new(Decimal::ZERO, two.clone())?));
assert!(values[1].encloses(Interval::new(two, Decimal::from(4))?));
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

For each admissible matrix, interval i contains its ith eigenvalue in
nondecreasing order, counting multiplicities. Intervals may overlap.
The returned eigenvectors are approximate. The sweep tolerance controls
the midpoint solve and places no direct bound on the enclosure widths.

Compute the midpoint matrix A₀ at the requested precision, rounding
ties to even and clipping each center to its input interval. Keep
singleton entries exact. If opposite signs nearly cancel to a nonzero
center below the solver's exponent range, choose zero. For each center
take the larger distance to the two original endpoints. The maximum row
sum of these distances bounds the spectral norm of A − A₀ by symmetry.
This `input_radius` includes the effect of rounding the center.

For the rounded midpoint eigenpairs D and V, the exact diagnostics
give the largest absolute entries r of R = A₀V − VD and g of VᵀV − I.
Use δ = n g as an upper bound on the latter matrix's spectral norm.
If the upward bound reaches one, the result is `Unresolved`.
Otherwise V has a polar decomposition UP with orthogonal U and
positive definite P. Its smallest singular value is at least √(1−δ).
For B = UᵀA₀U − D and E = UᵀR, symmetry gives

```text
E + Eᵀ = BP + PB.
```

On a unit eigenvector x of B with eigenvalue λ, this gives
|λ| √(1−δ) ≤ |λ| xᵀPx = |xᵀEx| ≤ ‖R‖₂ ≤ n r.
Thus `solver_radius` = n r / √(1−δ) bounds the spectral norm of B.
Weyl's inequality, first for D and UᵀA₀U and then for A₀ and A, bounds
each ordered displacement by the sum of the two radii. Evaluate the
radii at 12 extra digits, rounding the square root and its argument
down and upper bounds up. Subtract and add the total radius to each
returned value, rounding endpoints outward at the requested precision.

The [tests](tests/verified_eigen.rs) check exact rational inequalities
for the solver radius and both ordered quadratic roots, repeated and
crossing eigenvalues, strict rejection at δ = 1 and scale extremes.

### Limits for both symmetric methods

Symmetry is checked before rounding. Order is limited to 16, sweeps to
64 and context precision to 512 digits. Nonzero inputs including the
tolerance require at most 512 digits and absolute adjusted exponent at
most 512. Zero entries are normalized. Intermediate rotation results
and returned eigenpairs have an absolute adjusted exponent limit of
4,096. Exact dot products admit up to 32,768 decimal places of span.
Overflow and underflow are errors. The empty matrix has no eigenpairs
and both error measures are zero. Each sweep and the final diagnostics
cost O(n³) arithmetic with O(n²) storage.

## Upper Hessenberg reduction

Use `DecimalHessenberg::decimal_hessenberg` with a square matrix of
`Decimal` entries. It returns H with zeros below the first subdiagonal
and a full, approximately orthogonal matrix Q satisfying A Q ≈ Q H.
The input may be nonsymmetric and have nonreal eigenvalues.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::{Context, Decimal};
use numkit_arrays::DecimalHessenberg;

// A single reflection reveals a rotation block with eigenvalues ±25i.
let a = arr2(&[[0, -15, 20], [15, 32, 24], [-20, 24, 18]]).mapv(Decimal::from);
let r = a.decimal_hessenberg(&mut Context::new(24)?)?;
assert_eq!(r.h, arr2(&[[0, 25, 0], [-25, 0, 0], [0, 0, 50]]).mapv(Decimal::from));
assert_eq!(r.reflections, 1);
assert_eq!(r.max_residual, Decimal::ZERO);
assert_eq!(r.max_orthogonality_error, Decimal::ZERO);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

For each column j, start a Householder reflector F at row j+1 and
stop at the last nonzero entry. Skip the reflection when the column
already has the required zeros. This preserves existing upper block
triangular splits. Choose the target subdiagonal sign opposite to
the leading component to avoid cancellation. Replacing H by F H F
and Q by Q F preserves A Q = Q H in exact arithmetic because F² = I.
Already processed columns remain unchanged. A zero subdiagonal of
the returned H allows a split into diagonal blocks. A general block
may still need further reduction to determine its eigenvalues.

The two diagnostics are exact for the rounded outputs. `max_residual`
is the maximum absolute entry of A Q − Q H. `max_orthogonality_error`
is the maximum absolute entry e of QᵀQ − I. The reduction requires
n e < 1 for order n, bounding the infinity norm of QᵀQ − I strictly
below one and proving Q is invertible. Failure of this sufficient
condition gives `UnresolvedBasis`. A small residual alone does not
bound individual eigenvalue errors for general nonsymmetric matrices.

Order is limited to 32 and precision to 512 digits. Nonzero inputs
require at most 512 digits and absolute adjusted exponent ≤512.
The shared QR reflectors use exact dot product accumulation, fused
updates, 16 extra working digits and ties to even. Final rounding
uses the caller's context. Conditions accumulate with deferred traps.
The routine checks a working absolute adjusted exponent limit of
8,192 and a dot product span of 32,768 places. Reduction and checks
take O(n³) arithmetic operations and O(n²) decimal storage.

## Real Schur decomposition

With `DecimalSchur`, call `decimal_schur(tolerance, max_steps, cx)` to
compute A Q ≈ Q T. The real block upper triangular T contains scalar
real eigenvalues and 2 × 2 blocks for complex conjugate pairs. Each
nonzero subdiagonal entry marks one such block. No ordering, balancing
or equal-diagonal normalization of complex blocks is assumed.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::{Context, Decimal};
use numkit_arrays::DecimalSchur;

// The eigenvalues are 1 ± i even though the subdiagonal is tiny.
let a = arr2(&[
    [Decimal::ONE, Decimal::new(1, -40)],
    [Decimal::new(-1, 40), Decimal::ONE],
]);
let r = a.decimal_schur(&Decimal::new(1, 16), 0, &mut Context::new(30)?)?;
assert_eq!(r.complex_pairs, 1);
assert_eq!(r.t, a);
assert_eq!(r.max_residual, Decimal::ZERO);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Start with the [upper Hessenberg reduction](#upper-hessenberg-reduction)
before final rounding. In an active block of order ≥3, test a candidate
link c in neighboring entries `[[a, b], [c, d]]` against both
|c| ≤ τ (|a| + |d|) and |b c| ≤ τ |d (a − d)|, where τ is the relative
tolerance. The latter is the Ahues–Tisseur product check after
cancelling a common scale and omitting the machine underflow floor.
Both comparisons use exact ratios. This guards against splitting
on a small c amplified by a large b.

For an unreduced block, apply a Francis implicit double-shift QR
sweep. The trailing pair determines a quadratic shift polynomial.
Evaluate its first column exactly on the active block before rounding
the three entries for the initial reflection. Chase the bulge with
short Householder similarities. On every tenth consecutive sweep
without deflation, use an exceptional repeated shift d ± 3 |c| / 4,
alternating the sign. This can break cycles such as the companion
matrix of x⁴ − 1.

Classify isolated 2 × 2 blocks **before** tolerance splitting, using
the exact discriminant Δ = (a − d)² + 4 b c. For Δ ≥ 0 triangularize
by a reflection from the eigenvector (λ − d, c), choosing the root
that avoids cancellation in λ − d. Otherwise keep the block and
recheck Δ < 0 on the returned decimals. If rounding loses the pair,
`UnresolvedPair` identifies its starting row.

Order is limited to 16. Choose 0 ≤ τ < 1 and 0–512 global steps.
Each sweep or real pair reduction counts once. Classifying a complex
pair or splitting a negligible link costs no step. Convergence is
not guaranteed, especially with zero tolerance or extreme scaling.
`NoConvergence` gives the step count and active row range `start..end`.
The Hessenberg precision and arithmetic limits apply. The method uses
16 guard digits and final caller rounding, preserving deferred traps.
For order n and k steps the work is O(n³ + k n²) arithmetic operations
with O(n²) decimal storage, excluding coefficient bit growth.

Inspect the exact maximum entrywise errors in A Q − Q T and QᵀQ − I
for the rounded output. The same strict independence check as in the
Hessenberg reduction applies. The spectrum described by the blocks is
that of T. The eigenvalues of a nonnormal input may be highly sensitive
to rounding and the perturbations from deflation.

### Schur spectrum and backward error

Call `DecimalSpectrum::decimal_spectrum` with the same arguments as
[`decimal_schur`](#real-schur-decomposition). It computes fresh factors
and returns them in `schur` alongside the spectrum of the **single
nearby matrix B = Q T Q⁻¹**. The rectangles cover the eigenvalues of B
with algebraic multiplicity in Schur block order. An empty input gives
an empty spectrum and zero error.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::{Context, Decimal, Rational};
use numkit_arrays::DecimalSpectrum;

let a = arr2(&[[1, 2], [-1, 1]]).mapv(Decimal::from);
let r = a.decimal_spectrum(&Decimal::ZERO, 0, &mut Context::new(3)?)?;
// The eigenvalues are 1 ± i√2. The positive imaginary part comes first.
assert_eq!(r.eigenvalues[0].im.as_bounds(),
           (&Decimal::new(141, 2), &Decimal::new(142, 2)));
assert_eq!(r.backward_error_squared_upper, Rational::ZERO);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Each real singleton is exact. In a complex block `[[a, b], [c, d]]`
the real part (a + d) / 2 and squared imaginary magnitude
−((a − d)² + 4 b c) / 4 are terminating decimals. Compute both exactly
and round the square root outward. Check both endpoint squares against
the exact radicand and reflect the interval for the conjugate root.
As diagnostics, real parts can exceed caller precision. Imaginary
endpoints use caller precision with wide exponent limits, including
when cancellation gives an imaginary part below the caller's exponent
range. Arithmetic conditions accumulate with deferred traps.

For order n let r and e be the largest absolute entries of A Q − Q T
and QᵀQ − I. The spectral norm of QᵀQ − I is at most n e < 1, so the
squared smallest singular value of Q is at least 1 − n e. Since
A − B = (A Q − Q T) Q⁻¹ and the Frobenius norm of A Q − Q T is at most
n r, the exact rational `backward_error_squared_upper` = (n r)² / (1 − n e)
bounds the **absolute squared Frobenius norm** of A − B. This measures
the input perturbation. A highly nonnormal A may have eigenvalues
outside these rectangles even when the bound is small.

## Verified eigenvalue counts for interval matrices

Use `VerifiedGershgorin` on square ndarray or nalgebra matrices with
`Interval<Decimal>` or `Complex<Interval<Decimal>>` entries. Symmetry
is unnecessary. The returned `GershgorinCover` gives one region per
logical row. Each connected component contains exactly as many
eigenvalues, counted with algebraic multiplicity, as it has rows.
A single isolated region thus contains one eigenvalue even for a
non-singleton diagonal interval. No eigenvectors are computed.

```rust
# #[cfg(feature = "nalgebra")] {
use nalgebra::Matrix3;
use numkit::{Complex, Decimal, Interval, Rational};
use numkit_arrays::VerifiedGershgorin;

let mut a = Matrix3::new(6, -1, 0, 4, 6, 0, 0, 0, 20)
    .map(|n| Interval::singleton(Decimal::from(n)).unwrap());
a[(2, 2)] = Interval::new(Decimal::from(20), Decimal::from(21))?;
let cover = a.verified_gershgorin(24)?;
assert_eq!(cover.components(), &[vec![0, 1], vec![2]]);
assert!(cover.excludes_zero());
let lambda = Complex::new(Rational::from_integer(6), Rational::from_integer(2));
assert!(cover.regions()[1].contains(&lambda));
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

A region consists of its diagonal rectangle expanded by a closed
Euclidean disk. Real intervals have zero imaginary width. For each
off-diagonal entry, take the largest absolute real and imaginary
coordinates x and y. Their joint maximum occurs at a corner. Compute
x²+y² exactly, convert the terminating result exactly and round its
square root upward to the requested precision. Check that squaring
the bound covers the original sum. If either axis is zero the other
magnitude is exact. The radius is the exact rational **sum of these
individual modulus bounds**.

Two regions intersect precisely when the squared gaps between their
real and imaginary intervals sum to at most the squared sum of their
radii. Overlapping axes contribute zero gap. Comparisons use exact
rationals, and tangency joins the same component. The read-only
`components()` lists sort row indices within each component and order
components by their first row. If no region contains zero, every
admissible matrix is nonsingular. Zero containment is inconclusive.

To see why the count holds, fix any admissible matrix and continuously
scale its off-diagonal entries from zero to full size. The Gershgorin
row disks stay inside the fixed cover throughout. Eigenvalues vary
continuously as a multiset, so none can cross the gap between disjoint
components. At zero scaling the eigenvalues are the diagonal entries,
one per row. This argument applies to every matrix in the family.

Order is limited to 32 and precision to 1 through 4,096 digits. Before
expanding a nonzero endpoint, check at most 1,024 coefficient digits,
adjusted exponent below 1,024 and scale at most 1,024. A zero endpoint
becomes rational zero regardless of scale. The cover takes O(n²) entry
and pair checks. Coarser upper bounds can merge groups. The
[tests](tests/gershgorin.rs) include a dense complex family, a
nonsymmetric conjugate pair, repeated eigenvalues, exact contacts,
transitive overlap and a diagonal gap of 10⁻⁶⁰ beyond contact.

### Positive diagonal weights

Use `VerifiedWeightedGershgorin` when the off-diagonal entries in
different rows have very different sizes. Here the original first
radius is 100 and includes zero. The weights reduce it to 1/3 and
increase the second radius to 3/10. The two resulting components
exclude zero and each contains one eigenvalue.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::{Decimal as D, Interval, Rational};
use numkit_arrays::{VerifiedGershgorin, VerifiedWeightedGershgorin};

let a = arr2(&[
    [Interval::singleton(D::ONE)?, Interval::new(D::from(-100), D::from(100))?],
    [Interval::new(D::new(-1, 3), D::new(1, 3))?, Interval::singleton(D::from(3))?],
]);
assert!(!a.verified_gershgorin(1)?.excludes_zero());
let cover = a.verified_weighted_gershgorin(&[D::from(300), D::ONE], 1)?;
assert_eq!(cover.regions()[0].radius(), &Rational::new(1, 3)?);
assert_eq!(cover.regions()[1].radius(), &Rational::new(3, 10)?);
assert_eq!(cover.components(), &[vec![0], vec![1]]);
assert!(cover.excludes_zero());
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Given a positive finite weight per logical row, write D = diag(w).
The similar matrix D⁻¹ A D has the same diagonal entries and the same
eigenvalues with multiplicities as A. If mᵢⱼ bounds the magnitude of
entry (i,j) as above, the new radius in row i is
Σⱼ≠ᵢ mᵢⱼ wⱼ / wᵢ. Multiply and sum exactly, then divide once per row
as a rational. This preserves even nonterminating weight ratios. A
common positive scaling of all weights leaves every region unchanged.
The component count proof applies to the transformed family. Exact
intersection tests describe the returned regions. Overlap can arise
from overestimation even for well-separated eigenvalues.

The same precision, order and endpoint limits apply. Each weight
must also meet the 1,024-digit, adjusted exponent and scale limits
on nonzero endpoints before conversion. Weight ratios can exceed
those scale limits. Weighting adds O(n) rational storage, O(n²)
rational multiplications and O(n) rational divisions. The bit cost
depends on the coefficients and scales. The [tests](tests/weighted_gershgorin.rs)
include strided views, repeated eigenvalues in real and complex
families of order 32, exact tangency and weights at both scale extremes.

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
| Complex decimal intervals or balls | [`ComplexBoxDot`](src/complex_product.rs) | 4,096 digits and absolute adjusted exponent 4,096 per nonzero endpoint, center or radius |
| All rational widths | `RationalDot` | Available memory, with bounded inputs widened before multiplication |

## Verified Hermitian inertia

Use `VerifiedHermitianInertia` on matrices of
`Complex<Interval<Decimal>>` to count eigenvalues below, at and above
a real decimal shift. Every diagonal imaginary interval must be the
singleton zero. Mirrored boxes must have equal real intervals and
opposite imaginary intervals with the endpoint order reversed.
Each choice below the diagonal determines its conjugate above.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::{Complex, Decimal as D, Interval};
use numkit_arrays::VerifiedHermitianInertia;

let axis = |x| Interval::singleton(D::from(x)).unwrap();
let z = |a, b| Complex::new(axis(a), axis(b));
let a = arr2(&[[z(0, 0), z(3, -4)], [z(3, 4), z(0, 0)]]);
let counts = a.verified_hermitian_inertia(&D::from(5))?;
assert_eq!(counts.negative, 1..=1);
assert_eq!(counts.zero, 1..=1);
assert_eq!(counts.positive, 0..=0);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Represent each entry a + ib by `[[a, −b], [b, a]]` and apply the
[symmetric inertia](#verified-symmetric-inertia) comparison to the
real matrix of twice the order. Both real rows receive the sum of
the component radii. This representation takes a unitary spectral
decomposition to an orthogonal one with each eigenvalue repeated
twice. Halving the bounds and restricting them to integers recovers
counts for the original order.

The real kernel's endpoint and work limits therefore allow complex
orders through 16. Point matrices give exact counts. Interval bounds
can be conservative. The [tests](tests/hermitian_inertia.rs) use
Gaussian integer congruences and compare uncertain boxes against
the characteristic polynomial of two-row Hermitian matrices.

## Verified symmetric inertia

Use `VerifiedInertia` to count eigenvalues below, at and above a
chosen decimal shift. Both adapters accept symmetric matrices of
`Interval<Decimal>`. Mirrored intervals must agree and share a single
choice. Multiplicities count, including ties at the shift.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::{Decimal as D, Interval};
use numkit_arrays::VerifiedInertia;

let two = Interval::singleton(D::from(2))?;
let x = Interval::new(-D::ONE, D::ONE)?;
let a = arr2(&[[two.clone(), x.clone()], [x, two]]);

// All choices are positive definite. At shift 1 a tie is possible.
assert_eq!(a.verified_inertia(&D::ZERO)?.positive, 2..=2);
let at_one = a.verified_inertia(&D::ONE)?;
assert_eq!(at_one.negative, 0..=0);
assert_eq!(at_one.zero, 0..=2);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Let M be the midpoint and D the diagonal matrix of row sums of
entry radii. Any symmetric perturbation F in the family satisfies
`|vᵀFv| ≤ vᵀDv` by `2|vᵢvⱼ| ≤ vᵢ² + vⱼ²`. Thus each ordered eigenvalue
of M + F lies between the corresponding eigenvalues of M − D and
M + D. Counting the eigenvalues of these two comparison matrices
strictly below and above the shift gives bounds on both counts.
Subtract their sums from the order to bound the number of ties.
The upper counts may occur for different matrices, so the lower
tie bound is clamped at zero.

Each comparison uses exact rational symmetric elimination after
subtracting the shift. A nonzero diagonal gives a one-row pivot.
With a zero diagonal throughout the remaining block, a nonzero
off-diagonal b supplies a two-row pivot `[[0,b],[b,0]]` of opposite
signs. Each Schur complement preserves the remaining inertia by
congruence. A trailing zero block counts entirely as ties.

Point matrices give exact counts with a single elimination. For
uncertain entries the bounds can be conservative. In the example,
the upper tie bound at one is two, although at most one eigenvalue
can equal one. Empty matrices give zero counts. Orders through 32
use cubic rational arithmetic and quadratic storage. Rational bit
sizes can grow during elimination. The shift must be finite and both
shift and entries use the [verified solve](#verified-interval-linear-systems)
endpoint limits. [Tests](tests/inertia.rs) cover repeated roots, block
pivots, low-order characteristic polynomials and uncertain families.

### Singular values relative to a threshold

`VerifiedSingularCounts` verifies how many of the min(m, n) singular
values of an m × n real interval matrix lie below, at and above a
finite nonnegative decimal threshold. The count above zero is rank.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::{Decimal as D, Interval};
use numkit_arrays::VerifiedSingularCounts;

let entry = |x| Interval::singleton(D::from(x)).unwrap();
let a = arr2(&[
    [entry(3), entry(4), entry(0)],
    [entry(-4), entry(3), entry(0)],
]);
assert_eq!(a.verified_singular_counts(&D::ZERO)?.above, 2..=2);
assert_eq!(a.verified_singular_counts(&D::from(5))?.equal, 2..=2);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

The symmetric dilation `[[0, A], [Aᵀ, 0]]` uses the same choice in both
copies of each interval. A singular value decomposition shows that
its eigenvalues are the pairs ±σ together with |m − n| extra zeros.
At a positive threshold all negative partners (including −0) and
extra zeros lie strictly below it. Remove max(m, n) from that count
and keep the count above the threshold. Restrict both ranges to
0 through min(m, n) before bounding the number of ties by subtraction.
At zero each strict count equals rank, so intersect both rank bounds
and subtract from min(m, n) for the zero multiplicity.

The [symmetric inertia](#verified-symmetric-inertia) limits apply to
the dilation, including m + n ≤ 32. A zero dimension gives empty
singular value lists. Counts are exact for point matrices and can
be conservative for interval families. The [tests](tests/singular_counts.rs)
check both adapters against two-row Gram matrices, including
transposes, repeated values, rank loss and uncertain entries.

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

### Verified Cholesky factors

`VerifiedCholesky` checks a symmetric family of real interval matrices.
Mirrored entries must be equal intervals and represent one shared
value. A certificate encloses every lower triangular factor with
positive diagonal and reports exact rational pivot bounds.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::{Decimal as D, Interval, Rational as Q};
use numkit_arrays::{CholeskyVerification, VerifiedCholesky};

let x = Interval::new(-D::ONE, D::ONE)?;
let a = arr2(&[
    [Interval::singleton(D::from(2))?, x.clone()],
    [x, Interval::singleton(D::ONE)?],
]);
let CholeskyVerification::Certified { lower, pivots } =
    a.verified_cholesky(8)? else {
    panic!("expected positive pivots");
};
assert_eq!(pivots[1], (Q::new(1, 2)?, Q::ONE));
assert_eq!(lower[(0, 1)], Interval::singleton(D::ZERO)?);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

At a strictly positive pivot d with column v below the diagonal,
update the trailing matrix by subtracting vvᵀ/d in rational interval
arithmetic. The diagonal uses the range of each square, including
zero if the interval crosses zero. The pivot decisions are independent
of output precision. A pivot with upper bound at most zero proves
that no member is positive definite (`NonPositive`). A pivot admitting
both zero and positive values is `Unresolved`. Dependency between
entries can cause this even for a uniformly positive definite family.

On success, enclose √d and each vᵢ/√d by rounding the signed squares
d and vᵢ|vᵢ|/d outward at 2p + 4 digits, followed by directed signed
square roots at p digits. Here the signed square root of t means
sign(t)√|t|. Bounds on different entries need not be jointly attainable.

Orders 0 through 16 and precisions 1 through 1,024 use the
[verified solve](#verified-interval-linear-systems) input endpoint limits.
Each stored rational Schur endpoint must fit 8,192 bits per reduced
numerator and denominator. Larger endpoints return
`CholeskyError::Limit`. Intermediate expressions can grow before
reduction. The algorithm uses cubic rational work and quadratic storage.
[Tests](tests/verified_cholesky.rs) compare 729 three-row matrices at
three precisions using exact minors and signed squares.

### Verified Hermitian Cholesky factors

`VerifiedComplexCholesky` accepts Hermitian matrices of
`Complex<Interval<Decimal>>`. Each diagonal imaginary interval must
be exactly zero. A box and its transpose must be conjugates and
represent a shared choice. A certificate bounds every factor L in
`A = LL*` with real positive diagonal, where `*` denotes conjugate transpose.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::{Complex, Decimal as D, Interval};
use numkit_arrays::{CholeskyVerification, VerifiedComplexCholesky};

let entry = |a, b| Complex::new(
    Interval::singleton(D::from(a)).unwrap(),
    Interval::singleton(D::from(b)).unwrap(),
);
let a = arr2(&[[entry(4, 0), entry(2, 2)], [entry(2, -2), entry(6, 0)]]);
let CholeskyVerification::Certified { lower, .. } =
    a.verified_complex_cholesky(6)? else {
    panic!("expected a positive definite matrix");
};
assert_eq!(lower[(1, 0)], entry(1, -1));
assert_eq!(lower[(1, 1)], entry(2, 0));
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

The rational Schur update subtracts `vᵢ conj(vⱼ)/d`. On the diagonal,
use the sum of the two coordinate squares for the squared modulus.
This keeps the diagonal real and captures a zero minimum for any
coordinate interval crossing zero. Divide each component of v by
√d using the same signed-square bounds as for real inputs. The
[real Cholesky limits](#verified-cholesky-factors) and pivot outcomes
apply, including the 8,192-bit cap for each stored component endpoint.
The [tests](tests/verified_complex_cholesky.rs) cover a Gaussian integer
factor, 512 corners of a complex interval family, conjugacy violations
and inconclusive or nonpositive pivots.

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

## Decimal LU factorization

Use `DecimalLu` for a square matrix with partial row pivoting. The
factor owns its packed matrix and row permutation, so it can solve
several systems with different right-hand sides.

```rust
# #[cfg(feature = "nalgebra")] {
use nalgebra::{Matrix2, Vector2};
use numkit::{Context, Decimal};
use numkit_arrays::DecimalLu;

let a = Matrix2::new(0, 2, 4, 1).map(Decimal::from);
let b = Vector2::new(6, 7).map(Decimal::from);
let mut cx = Context::new(24)?;
let lu = a.decimal_lu(&mut cx)?;
assert_eq!(lu.permutation(), &[1, 0]);
assert_eq!(lu.solve(&b, &mut cx)?, Vector2::new(1, 3).map(Decimal::from));
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

The packed matrix holds U on and above the diagonal and the strict
lower part of L below it. L has a unit diagonal. When reconstructing
L U, compare row i to row `permutation()[i]` of the original matrix.
Factorization rounds the input into the supplied context, takes the first
largest-magnitude pivot in each active column and swaps whole rows,
including earlier multipliers. Each trailing update uses a fused
multiply-add. Substitution permutes the right-hand side, then rounds
each `DecimalDot` residual once before any division.

`LuError::ZeroPivot` means the active column vanished at the working
precision. This can happen to a nonsingular input, and rounding can
also leave a nonzero pivot on a singular system. For exact decisions,
use `ExactDeterminant` over rational values. Check the solution residual
against the original inputs, particularly for ill-conditioned systems.
A higher solve precision cannot restore digits lost during factorization.

Both adapters accept strided views and the empty square system.
The limits are order 128, precision 1024, at most 1024 significant digits
and absolute adjusted exponent 1024 per nonzero input, and 32,768 places
per substitution residual. A limit error returns no partial result.
Arithmetic flags remain sticky, including on errors. Overflow and underflow
return `LuError::Arithmetic`. Traps remain deferred. Factorization takes
O(n³) decimal operations and O(n²) entries. Solving takes O(n²) operations.

### Blocked decimal LU

Import `DecimalBlockedLu` and call `decimal_lu_blocked(block_size, &mut cx)`
to factor in panels. With `rayon` enabled, `par_decimal_lu_blocked` has
the same arguments. Both return a reusable `Lu` and accept ndarray
and nalgebra views. A panel can be wider than the matrix.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::{arr1, arr2};
use numkit::{Context, Decimal};
use numkit_arrays::DecimalBlockedLu;

let a = arr2(&[[1, 1], [4, 2]]).mapv(Decimal::from);
let b = arr1(&[3, 8]).mapv(Decimal::from);
let mut cx = Context::new(24)?;
let lu = a.decimal_lu_blocked(1, &mut cx)?;
assert_eq!(lu.permutation(), &[1, 0]);
assert_eq!(lu.solve(&b, &mut cx)?, arr1(&[1, 2]).mapv(Decimal::from));
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

For each panel, pivot over all remaining rows and swap whole rows,
including earlier L multipliers and the untouched trailing columns.
Eliminate inside the panel, form U₁₂ by triangular substitution and
update the trailing matrix A₂₂ ← A₂₂ − L₂₁ U₁₂ in column tiles.
Each entry still receives one fused update for each nonzero multiplier
in increasing pivot order. On successful factorization, the packed
entries (including their quanta), permutation and conditions agree with
the original algorithm throughout its supported range.

The panel precedes U₁₂ and the trailing update. A zero pivot inside a
panel can therefore precede overflow in a later column that the original
algorithm would visit first. Within the trailing update, process rows
in order, then tiles in each row. Rayon workers operate on independent
rows with fresh status flags. Merge flags in row order up to and including
the first failing row and discard any later results. This gives the
same failure and status as serial blocking with the same block size.

Choose a width from 1 through 128. The matrix order n may reach 512
and precision p may reach 1,024, provided n²p ≤ 16,777,216. This keeps
the maximum rounded coefficient-digit count at the earlier 128 × 128
budget. Storage also includes n² decimal headers and allocation overhead.
In a dense solve the factorization uses at most n(n−1)/2 divisions and
n(n−1)(2n−1)/6 fused updates, plus pivot comparisons and row exchanges.
Input and arithmetic limits otherwise match the original LU. Substitution
uses the same `Lu::solve` limits and rounding rules. Results approximate
the solution and carry no certified forward error bound.

#### Dense LU timings

Run the `lu_timings` example from `integrations/arrays` to compare
factor storage, permutation and flags, and measure the three paths.

```sh
cargo run --release --locked --features ndarray,rayon --example lu_timings
```

Two local runs used Rust 1.94.0 on a shared AMD EPYC 9V74 runner
restricted to three logical CPUs. Each run used the median of five
factorizations at 18 digits, switching the order of the algorithms.
The inputs are dense, diagonally dominant matrices with reversed rows.
Times in milliseconds include packing the factors. Both blocked paths
use a panel width of 16. Only the trailing update runs in parallel.

| n | Original | Blocked | Blocked with three workers |
| ---: | ---: | ---: | ---: |
| 16 | 0.166–0.173 | 0.167–0.269 | 0.165–0.173 |
| 32 | 1.48–1.54 | 1.60–1.73 | 1.30–1.42 |
| 64 | 14.79–16.43 | 13.94–16.83 | 9.84–11.71 |
| 128 | 105.80–112.97 | 120.39–136.00 | 65.24–84.16 |
| 160 | Over limit | 260.54–280.65 | 129.37–145.68 |

Serial blocking often cost more than unblocked elimination on these
inputs. Both runs measured a lower median for three workers at orders
32 through 128 compared with the original method. At order 16 the
entire matrix fits in one panel, so both blocked paths run serially.
The crossover depends on the panel width, matrix entries, precision
and available cores.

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

### Parallel accumulation

Enable the optional `rayon` feature alongside the desired matrix adapter.
Import `ParallelMatMul` for `par_checked_matmul` on ndarray, nalgebra
and faer. For scaled products αAB + βC, import `ParallelGemm` for
`par_checked_gemm` on ndarray and nalgebra. The arguments match the
corresponding serial operations. The default feature set is unchanged.

```rust
# #[cfg(all(feature = "ndarray", feature = "rayon"))] {
use ndarray::arr2;
use numkit::{Context, Decimal};
use numkit_arrays::ParallelMatMul;

let a = arr2(&[[Decimal::from(2), Decimal::from(3)],
               [Decimal::from(5), Decimal::from(7)]]);
let mut cx = Context::new(8)?;
let gram = a.par_checked_matmul(&a.t(), |dot| Ok(dot.finish_round(&mut cx)))?;
assert_eq!(gram[(0, 1)], Decimal::from(31));
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Workers on the current Rayon pool produce independent entries. Each
entry follows the serial order along the inner dimension, including
when that dimension is empty. The calling thread invokes `finish` in
logical order, preserving mutable captures such as a decimal context.
An accumulator error skips finalization of that entry. An error from
either phase stops subsequent finalizers and reports the first logical
failure. Workers may already have computed later entries. Keep custom
`DotElement` and `GemmElement` implementations free of side effects.

The result and one window of exact states are reserved before arithmetic.
Each window holds at most 256 entries, reduced to fit 1 MiB of inline
state or a single larger entry. Heap storage inside the accumulators
depends on the values and their precision. A failed reservation gives
`Error::Shape`. The extra scheduling, storage and ordered finalization
can outweigh the benefit of parallel accumulation for small products.

#### Timing the crossover

Run from `integrations/arrays` to compare the serial and parallel paths.

```sh
cargo run --release --locked --features ndarray,rayon --example matrix_timings
```

The example compares equal results, then alternates which operation runs
first in seven sample pairs on prebuilt Rayon pools. Times include result
allocation, finalization and destruction. Inputs are dense n × n ndarray
matrices of `Fixed32<1>`. Matrix products round to the input scale using
ties-to-even. GEMM computes (2/3)AB − (3/5)A and returns exact rationals.

The following local sample used Rust 1.94.0 in release mode on a shared
AMD EPYC 9V74 runner with affinity restricted to three logical CPUs.
For each of five runs, divide the serial median by the parallel median
from the same pool. The first three result columns show the median
of those five ratios. The last shows the full timing range of the 35
three-worker parallel samples, in microseconds per product.

| Product | n | 1 worker | 2 workers | 3 workers | 3 workers (μs) |
| --- | ---: | ---: | ---: | ---: | ---: |
| AB | 2 | 0.81× | 0.51× | 0.36× | 1.67–3.18 |
| GEMM | 2 | 1.04× | 0.76× | 0.59× | 1.63–7.57 |
| AB | 4 | 0.86× | 1.00× | 0.76× | 4.56–10.61 |
| GEMM | 4 | 1.09× | 1.15× | 0.97× | 4.60–15.49 |
| AB | 8 | 0.96× | 1.31× | 1.60× | 16.54–30.78 |
| GEMM | 8 | 1.04× | 1.20× | 1.14× | 20.48–256.44 |
| AB | 16 | 1.00× | 1.44× | 1.74× | 112.66–573.49 |
| GEMM | 16 | 1.05× | 1.77× | 1.62× | 143.25–1770.31 |
| AB | 32 | 0.96× | 1.64× | 1.83× | 813.62–2932.98 |
| AB | 64 | 0.99× | 1.81× | 2.45× | 6446.13–15912.16 |

For three workers both operations were faster by 8 × 8 on these inputs.
The 64 × 64 AB ratios varied from 1.47× to 2.61× between runs. CPU
load, scheduling, coefficient sizes and the cost of the serial finalizer
can move the crossover. Choose the parallel call explicitly and measure
with representative inputs.

## Verified interval matrix products

For matrices of `Interval<Decimal>`, import `VerifiedMatMul` and pass a
decimal context to `verified_matmul`. It uses the same layout, shape,
capacity and error index rules as `checked_matmul`. It rounds each
exact lower endpoint down and upper endpoint up at the very end.
Directed underflow remains valid, while overflow fails even if one
direction saturates to a finite value. Context flags accumulate across
entries, including on failure. The rounding mode and trap mask stay
unchanged. Use `Context::check` to inspect enabled traps.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::{Context, Decimal, Interval};
use numkit_arrays::VerifiedMatMul;

let x = Interval::new(Decimal::from(-2), Decimal::from(3))?;
let one = Interval::singleton(Decimal::ONE)?;
let a = arr2(&[[x.clone(), one.clone()]]);
let b = arr2(&[[x], [one]]);
let mut cx = Context::new(4)?;
let product = a.verified_matmul(&b, &mut cx)?;
assert_eq!(product[(0, 0)], Interval::new(Decimal::from(-5), Decimal::from(10))?);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

An entry is a sum of products. The minimum and maximum of a product
over two closed intervals occur at corners of their rectangle. For
independent input occurrences, the extrema of each term can be chosen
simultaneously within that entry. Summing the term extrema therefore
gives its exact range. Different output entries may share inputs, so
the returned bounds do not describe correlations. Passing overlapping
views is safe. If repeated input values are meant to represent a single
variable, independent choices can widen the enclosure.

The `IntervalDot` accumulator uses exact decimal interval products and
fused multiply-adds before `finish_round`. Use it directly, through
`CheckedArray::exact_dot` or in a `checked_matmul` finalizer. An empty
inner dimension yields point zeros. Nonzero endpoints must have at
most 4096 digits and adjusted exponents from −4096 to 4096. This
bounds coefficient alignment even under extreme cancellation. A
product has no place below 10⁻¹⁶³⁸² or adjusted exponent above 8193.
An array dot product needs at most 20 additional carry digits on
64-bit platforms. These totals fit the exact decimal precision limit.
Extreme zero scales are normalized before arithmetic.

Run `cargo test --locked --features ndarray`,
`cargo test --locked --features nalgebra`,
`cargo test --locked --features faer` and
`cargo test --locked --all-features` in this directory.

## Full decimal SVD

Use `DecimalFullSvd::decimal_full_svd` for square left and right bases.
The method calls the [compact SVD](#compact-decimal-svd) with the same
parameters. For m × n input it returns U of shape m × m, V of shape n × n
and the diagonal of the rectangular Σ in A ≈ U Σ Vᵀ. It preserves the
first `retained` columns of both compact factors and their singular values,
including the rounding and quantum of each entry. The diagonal is padded
with zeros to length min(m, n).

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::{Context, Decimal};
use numkit_arrays::DecimalFullSvd;

let a = arr2(&[[3, 0], [4, 0], [0, 0]]).mapv(Decimal::from);
let mut cx = Context::new(30)?;
let f = a.decimal_full_svd(&Decimal::ZERO, &Decimal::ZERO, 0, &mut cx)?;
assert_eq!(f.retained, 1);
assert_eq!(f.u.dim(), (3, 3));
assert_eq!(f.v.dim(), (2, 2));
assert_eq!(f.singular_values, [Decimal::from(5), Decimal::ZERO]);
assert_eq!(f.max_residual, Decimal::ZERO);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Each new column contributes zero to the reconstruction. Consequently the
exact maximum entrywise residual is unchanged, even if the cutoff removed
a nonzero value. Additional directions need not be in the exact null
spaces. With no retained values the two bases are identity matrices,
including on empty axes.

To complete either basis, reorthogonalize a private copy of its rounded
columns with two passes of modified Gram-Schmidt. At each subsequent step
choose the coordinate axis with the smallest working sum of squared
entries in the corresponding row, breaking ties by lowest index. For
orthonormal columns this maximizes the norm left after projection.
Orthogonalize the axis in two passes and normalize it. Work at 16 extra
digits with ties to even, rounding the added columns in the caller's
context. Arithmetic conditions accumulate with deferred traps.

Independence is checked on the **returned** factors. For each square
factor Q of order d compute the exact largest absolute entry e of QᵀQ − I
and require d e < 1. This bounds the infinity norm strictly below one,
so QᵀQ is invertible. Orthogonality remains approximate. Inspect
`max_u_orthogonality_error` and `max_v_orthogonality_error` for the two
errors. `FullSvdError::UnresolvedBasis` means the sufficient check failed
or a working direction vanished. Higher precision or a tighter correlation
tolerance can help. Compact limits apply, including order ≤16 and
precision ≤512. Completion and checks add O(m³ + n³) arithmetic operations
and O(m² + n²) decimal storage.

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

## Verified singular values

`VerifiedSingularValues` accepts rectangular ndarray and nalgebra
matrices of independent `Interval<Decimal>` entries. The result encloses
all k = min(m, n) singular values in nonincreasing order, including ties
and zeros. The compact approximation can retain fewer values. Use
`rank_bounds()` for an inclusive range covering the rank of **every**
matrix in the input intervals. It counts positive lower and positive
upper endpoints separately.

```rust
# #[cfg(feature = "ndarray")] {
use ndarray::arr2;
use numkit::{Decimal, Interval};
use numkit_arrays::VerifiedSingularValues;

// The midpoint has rank one. The family also includes rank two.
let zero = Interval::singleton(Decimal::ZERO)?;
let a = arr2(&[
    [Interval::singleton(Decimal::from(4))?, zero.clone()],
    [zero, Interval::new(-Decimal::ONE, Decimal::ONE)?],
]);
let r = a.verified_singular_values(&Decimal::ZERO, &Decimal::ZERO, 0, 16)?;
assert_eq!(r.rank_bounds(), (1, 2));
assert_eq!(r.approximation.singular_values.len(), 1);
assert_eq!(r.values.len(), 2);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Use the same [rounded centers](#verified-ordered-eigenvalues) as in the
symmetric method. Let E contain the maximum distances from each center
to its two endpoints. For center matrix A₀ and any admissible A, the
bound ‖A − A₀‖₂ ≤ √(‖E‖₁ ‖E‖∞) uses the largest column and row sums.
This gives `input_radius`.

Compute the [compact SVD](#compact-decimal-svd) of A₀, retaining r values
and returning factors U, V and a diagonal Σ. The exact reconstruction
diagnostic bounds the error in B = UΣVᵀ. Use
`residual_radius` = √(mn) max |A₀ − B|, where the maximum is over all
entries. This covers both numerical error and discarded columns.

Write a = r max |UᵀU − I| and b = r max |VᵀV − I|. These bound the two
Gram defects in spectral norm. For every r-vector x,

```text
max(0, 1−a) ‖x‖² ≤ ‖Ux‖² ≤ (1+a) ‖x‖²,
```

and the same inequalities hold for V with b. Apply the singular value
min-max characterization to left multiplication by U, then transpose
the remaining product and apply it to left multiplication by V.
For i ≤ r this bounds the ith singular value of B between the ith
diagonal entry of Σ times the lower and upper factors

```text
√(max(0, 1−a) max(0, 1−b))   and   √((1+a)(1+b)).
```

These two factors form `factor_bounds`. For i > r use zero since B has
rank at most r. Weyl's inequality bounds each singular value change
from B to A by the sum of the two radii. Use 16 extra digits and directed
square roots for the factors and radii. A final outward fused multiply-add
at the requested precision combines each scaled value with the total
radius. Clip negative lower endpoints to zero.

The compact SVD limits and sweep failure behavior apply. Even a zero
cutoff can leave nearly dependent columns with large correlation after
rounding. A positive cutoff can help convergence and the residual still
covers its effect. The [tests](tests/verified_singular_values.rs) check
all 64 corners of a 2 × 3 family and its transpose across five precisions
and three cutoffs, both Gram inequalities, rank variation, lost columns,
extreme scales and empty dimensions.
