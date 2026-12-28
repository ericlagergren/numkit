//! Uniform enclosures for independent decimal interval systems.
use core::fmt;

use numkit::{ConversionError, Rational};

use super::SolveError;

mod complex;
pub(crate) mod condition;
pub use complex::{VerifiedComplexInverse, VerifiedComplexSolve};

/// Result of testing an entire family of square systems.
///
/// For [`crate::VerifiedLeastSquares`], nonsingularity refers to the
/// normal matrix AᵀA. Its reference point is MᵀM for the midpoint
/// design M. The radius bounds coefficient displacement, while the
/// returned loss interval encloses the optimal residual sum of squares.
/// [`crate::VerifiedWeightedLeastSquares`] uses AᵀWA and MᵀCM for
/// diagonal weights W and their midpoint C.
#[derive(Debug, Clone, PartialEq)]
pub enum Verification<V> {
    /// Every admissible matrix is nonsingular. The bounds enclose the
    /// unique solutions for the supplied vector or every column of the
    /// inverse when solving against the identity. For least squares
    /// these are the unique solutions of the normal equations.
    Certified {
        /// Outward-rounded component intervals, including decimal rounding.
        bounds: V,
        /// Exact upper bound on the infinity norm of the iteration matrix.
        defect: Rational,
        /// Infinity-norm bound on each column's displacement from its exact
        /// midpoint solution, before conversion to decimal intervals.
        /// For an inverse this is the maximum of the column bounds.
        radius: Rational,
    },
    /// The exact midpoint is an admissible singular matrix. Other
    /// members of the family may still be nonsingular.
    SingularMidpoint {
        /// First zero-based column without a pivot.
        column: usize,
    },
    /// The sufficient contraction test failed. Nonsingularity is undecided.
    Unresolved {
        /// Computed infinity-norm bound, at least one.
        defect: Rational,
    },
}

mod pseudoinverse;
pub use pseudoinverse::{VerifiedComplexPseudoinverse, VerifiedPseudoinverse};

/// A malformed or unsupported verification request.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum VerificationError {
    /// Shape or workspace error from the exact elimination kernel.
    System(SolveError),
    /// A size or precision limit of [`VerifiedSolve::verified_solve`] was exceeded.
    Limit,
    /// Conversion to or from exact rationals failed.
    Arithmetic(ConversionError),
}

impl fmt::Display for VerificationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::System(e) => e.fmt(f),
            Self::Limit => f.write_str("interval solve size or precision limit exceeded"),
            Self::Arithmetic(e) => e.fmt(f),
        }
    }
}

impl core::error::Error for VerificationError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::System(e) => Some(e),
            Self::Limit => None,
            Self::Arithmetic(e) => Some(e),
        }
    }
}

impl From<ConversionError> for VerificationError {
    fn from(error: ConversionError) -> Self {
        Self::Arithmetic(error)
    }
}

/// Verified solutions for matrices and vectors of `Interval<Decimal>`.
pub trait VerifiedSolve<Rhs> {
    /// Owned vector of solution intervals in the input array library.
    type Output;

    /// Enclose solutions to all systems Ax = b allowed by the independent
    /// input intervals. Invert the midpoint matrix exactly over rationals.
    /// Require a strict infinity-norm contraction before returning a
    /// certificate. Only the final endpoints round, outward to `precision`
    /// significant digits. The empty square system has an empty solution.
    ///
    /// # Errors
    ///
    /// Rejects invalid shapes, order above 32 or precision outside 1..=4096.
    /// Nonzero endpoints require at most 1024 coefficient digits, an
    /// adjusted exponent below 1024 and a scale at most 1024.
    /// Arithmetic and capacity errors also propagate.
    /// Singular midpoints and failed contractions are [`Verification`] outcomes.
    fn verified_solve(
        &self,
        rhs: &Rhs,
        precision: usize,
    ) -> Result<Verification<Self::Output>, VerificationError>;
}

/// Uniform inverse enclosures for matrices of `Interval<Decimal>`.
pub trait VerifiedInverse {
    /// Owned column-major matrix of intervals in the input array library.
    type Output;

    /// Enclose every entry of every inverse of this interval matrix.
    /// Each input entry varies independently. One exact elimination of
    /// the midpoint matrix supports all columns. The strict contraction
    /// test and outward rounding are shared with [`VerifiedSolve`].
    ///
    /// A certificate reports the maximum of the column radii before
    /// decimal rounding. Each entry uses its own column's radius. For
    /// an empty square matrix the result is empty with both bounds zero.
    ///
    /// # Errors
    ///
    /// Returns [`VerificationError`] on nonsquare inputs, arithmetic
    /// failure, order above 32 or precision outside 1..=4096. Nonzero
    /// endpoints require at most 1024 coefficient digits, adjusted
    /// exponent below 1024 and scale at most 1024. Singular midpoints
    /// and failed contraction tests are [`Verification`] outcomes.
    fn verified_inverse(
        &self,
        precision: usize,
    ) -> Result<Verification<Self::Output>, VerificationError>;
}

pub(crate) mod least_squares;

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
pub(super) mod kernel {
    use core::ops::Index;

    use numkit::{Context, Decimal, Interval};

    use super::{super::elimination, Rational, SolveError, Verification, VerificationError};

    type Bounds = Interval<Decimal>;

    // Preflight powers of ten before conversion, including extreme quanta
    // on zeros which carry no magnitude.
    pub(crate) fn exact(x: &Decimal) -> Result<Rational, VerificationError> {
        if x.is_zero() {
            return Ok(Rational::ZERO);
        }
        if x.precision() > 1024 || x.adjusted() >= 1024 || x.scale() > 1024 {
            return Err(VerificationError::Limit);
        }
        Ok(x.to_rational()?)
    }

    pub(super) fn split(x: &Bounds) -> Result<(Rational, Rational), VerificationError> {
        let (a, b) = x.as_bounds();
        let (lo, hi) = (exact(a)?, exact(b)?);
        let half = Rational::new(1, 2)?;
        Ok(((&lo + &hi) * &half, (hi - lo) * half))
    }

    // The elimination kernel stores the inverse by columns.
    pub(super) fn apply(columns: &[Vec<Rational>], x: &[Rational]) -> Vec<Rational> {
        let mut product = vec![Rational::ZERO; x.len()];
        for (column, v) in columns.iter().zip(x) {
            for (sum, c) in product.iter_mut().zip(column) {
                *sum += c * v;
            }
        }
        product
    }

    pub(super) fn absolute(x: &Rational) -> Rational {
        if x < &Rational::ZERO { -x } else { x.clone() }
    }

    pub(super) fn max(values: &[Rational]) -> Rational {
        values.iter().max().cloned().unwrap_or(Rational::ZERO)
    }

    pub(crate) fn checked_context(
        shape: (usize, usize),
        rhs_len: Option<usize>,
        precision: usize,
    ) -> Result<Context, VerificationError> {
        elimination::dimensions(shape, rhs_len).map_err(VerificationError::System)?;
        if shape.0 > 32 || !(1..=4096).contains(&precision) {
            return Err(VerificationError::Limit);
        }
        Context::new(precision).map_err(|_| VerificationError::Limit)
    }

    enum RightHandSide {
        Vector {
            mid: Vec<Rational>,
            radii: Vec<Rational>,
        },
        Identity {
            stride: usize,
        },
    }

    pub(super) fn verify<'a, V>(
        shape: (usize, usize),
        matrix: &impl Index<(usize, usize), Output = Bounds>,
        rhs: impl ExactSizeIterator<Item = &'a Bounds>,
        precision: usize,
        output: impl FnOnce(Vec<Bounds>) -> V,
    ) -> Result<Verification<V>, VerificationError> {
        let cx = checked_context(shape, Some(rhs.len()), precision)?;
        let mut mid = Vec::with_capacity(shape.0);
        let mut radii = Vec::with_capacity(shape.0);
        for b in rhs {
            let (m, r) = split(b)?;
            mid.push(m);
            radii.push(r);
        }
        let rhs = RightHandSide::Vector { mid, radii };
        enclose(
            |i, j| split(&matrix[(i, j)]),
            shape.0,
            rhs,
            cx,
            |bounds| Ok(output(bounds)),
        )
    }

    pub(super) fn inverse<V>(
        shape: (usize, usize),
        matrix: &impl Index<(usize, usize), Output = Bounds>,
        precision: usize,
        output: impl FnOnce(Vec<Bounds>) -> Result<V, VerificationError>,
    ) -> Result<Verification<V>, VerificationError> {
        let cx = checked_context(shape, None, precision)?;
        enclose(
            |i, j| split(&matrix[(i, j)]),
            shape.0,
            RightHandSide::Identity { stride: 1 },
            cx,
            output,
        )
    }

    pub(super) type BoxEntry = numkit::Complex<Bounds>;

    pub(super) fn complex_context(
        shape: (usize, usize),
        rhs_len: Option<usize>,
        precision: usize,
    ) -> Result<Context, VerificationError> {
        let cx = checked_context(shape, rhs_len, precision)?;
        if shape.0 > 16 {
            return Err(VerificationError::Limit);
        }
        Ok(cx)
    }

    // Interleave Re, Im so each scalar a + ib becomes [[a, -b], [b, a]].
    // The real family allows the copies to vary independently. Every
    // complex system maps into that family, so contraction suffices.
    pub(super) fn complex_entry(
        matrix: &impl Index<(usize, usize), Output = BoxEntry>,
        i: usize,
        j: usize,
    ) -> Result<(Rational, Rational), VerificationError> {
        let z = &matrix[(i / 2, j / 2)];
        if i % 2 == j % 2 {
            split(&z.re)
        } else {
            let (m, r) = split(&z.im)?;
            Ok((if i.is_multiple_of(2) { -m } else { m }, r))
        }
    }

    #[expect(clippy::expect_used, reason = "each real column has even length")]
    pub(super) fn complex_bounds(data: Vec<Bounds>) -> Vec<BoxEntry> {
        let mut bounds = Vec::with_capacity(data.len() / 2);
        let mut axes = data.into_iter();
        while let Some(re) = axes.next() {
            let im = axes.next().expect("each real column has even length");
            bounds.push(BoxEntry::new(re, im));
        }
        bounds
    }

    pub(super) fn complex<'a, V>(
        shape: (usize, usize),
        matrix: &impl Index<(usize, usize), Output = BoxEntry>,
        rhs: Option<impl ExactSizeIterator<Item = &'a BoxEntry>>,
        precision: usize,
        output: impl FnOnce(Vec<BoxEntry>) -> Result<V, VerificationError>,
    ) -> Result<Verification<V>, VerificationError> {
        let cx = complex_context(shape, rhs.as_ref().map(ExactSizeIterator::len), precision)?;
        let n = 2 * shape.0;
        let rhs = if let Some(entries) = rhs {
            let mut mid = Vec::with_capacity(n);
            let mut radii = Vec::with_capacity(n);
            for z in entries {
                for axis in [&z.re, &z.im] {
                    let (m, r) = split(axis)?;
                    mid.push(m);
                    radii.push(r);
                }
            }
            RightHandSide::Vector { mid, radii }
        } else {
            // A real unit column gives both axes of the complex inverse.
            RightHandSide::Identity { stride: 2 }
        };
        let result = enclose(
            |i, j| complex_entry(matrix, i, j),
            n,
            rhs,
            cx,
            |data| output(complex_bounds(data)),
        )?;
        Ok(match result {
            Verification::SingularMidpoint { column } => {
                Verification::SingularMidpoint { column: column / 2 }
            }
            other => other,
        })
    }

    fn enclose<V>(
        entry: impl Fn(usize, usize) -> Result<(Rational, Rational), VerificationError>,
        n: usize,
        rhs: RightHandSide,
        mut cx: Context,
        output: impl FnOnce(Vec<Bounds>) -> Result<V, VerificationError>,
    ) -> Result<Verification<V>, VerificationError> {
        let mut mid = Vec::with_capacity(n * n);
        let mut radii = Vec::with_capacity(n);
        let mut row_sums = Vec::with_capacity(n);
        for i in 0..n {
            let mut row_sum = Rational::ZERO;
            let mut row = Vec::with_capacity(n);
            for j in 0..n {
                let (m, r) = entry(i, j)?;
                mid.push(m);
                row_sum += &r;
                row.push(r);
            }
            radii.push(row);
            row_sums.push(row_sum);
        }
        let inverse = match elimination::inverse(&mid, n) {
            Ok(inverse) => inverse,
            Err(SolveError::Singular { column }) => {
                return Ok(Verification::SingularMidpoint { column });
            }
            Err(error) => return Err(VerificationError::System(error)),
        };

        // For an identity right-hand side the midpoint solutions already
        // are the columns of R. No further elimination is needed.
        let (centers, b_radii) = match rhs {
            RightHandSide::Vector { mid, radii } => (vec![apply(&inverse, &mid)], radii),
            RightHandSide::Identity { stride } => (
                inverse.iter().step_by(stride).cloned().collect(),
                vec![Rational::ZERO; n],
            ),
        };

        // Reuse the elimination workspace for |R|. Only an inverse
        // request needs a second full copy to retain the signed centers.
        let mut abs_inverse = inverse;
        for entry in abs_inverse.iter_mut().flatten() {
            if *entry < Rational::ZERO {
                *entry = -core::mem::replace(entry, Rational::ZERO);
            }
        }
        // R = mid(A)^-1. Since R mid(A) = I exactly, |I - R A| <=
        // |R| rad(A) for every admissible A and every right-hand side.
        let growth = apply(&abs_inverse, &row_sums);
        let defect = max(&growth);
        if defect >= Rational::ONE {
            return Ok(Verification::Unresolved { defect });
        }

        let mut bounds = Vec::with_capacity(n * centers.len());
        let mut radius = Rational::ZERO;
        let margin = Rational::ONE - &defect;
        for x in centers {
            // |R(b - Ax)| <= |R| (rad(b) + rad(A) |x|) = z.
            let magnitude: Vec<_> = x.iter().map(absolute).collect();
            let mut residual = b_radii.clone();
            for (r, row) in residual.iter_mut().zip(&radii) {
                for (a, v) in row.iter().zip(&magnitude) {
                    *r += a * v;
                }
            }
            let z = apply(&abs_inverse, &residual);
            let rho = max(&z).checked_div(&margin)?;
            // Apply the component bound with this column's own radius.
            for ((center, g), value) in x.iter().zip(&growth).zip(z) {
                let r = value + g * &rho;
                let lo = Bounds::from_rational(&(center - &r), &mut cx)?
                    .into_bounds()
                    .0;
                let hi = Bounds::from_rational(&(center + &r), &mut cx)?
                    .into_bounds()
                    .1;
                bounds.push(Bounds::new(lo, hi)?);
            }
            radius = radius.max(rho);
        }
        Ok(Verification::Certified {
            bounds: output(bounds)?,
            defect,
            radius,
        })
    }
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, Array2, ArrayBase, Data, Ix1, Ix2, ShapeBuilder};
    use numkit::{Decimal, Interval};

    use super::{Verification, VerificationError, VerifiedInverse, VerifiedSolve, kernel};

    type Bounds = Interval<Decimal>;

    impl<S: Data<Elem = Bounds>> VerifiedInverse for ArrayBase<S, Ix2> {
        type Output = Array2<Bounds>;

        fn verified_inverse(
            &self,
            precision: usize,
        ) -> Result<Verification<Self::Output>, VerificationError> {
            kernel::inverse(self.dim(), self, precision, |data| {
                Array2::from_shape_vec(self.dim().f(), data)
                    .map_err(|_| VerificationError::System(super::SolveError::Capacity))
            })
        }
    }

    impl<S: Data<Elem = Bounds>, B: Data<Elem = Bounds>> VerifiedSolve<ArrayBase<B, Ix1>>
        for ArrayBase<S, Ix2>
    {
        type Output = Array1<Bounds>;

        fn verified_solve(
            &self,
            rhs: &ArrayBase<B, Ix1>,
            precision: usize,
        ) -> Result<Verification<Self::Output>, VerificationError> {
            kernel::verify(self.dim(), self, rhs.iter(), precision, Array1::from_vec)
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, DVector, Dim, Matrix, Storage, U1, Vector};
    use numkit::{Decimal, Interval};

    use super::{Verification, VerificationError, VerifiedInverse, VerifiedSolve, kernel};

    type Bounds = Interval<Decimal>;

    impl<R: Dim, C: Dim, S: Storage<Bounds, R, C>> VerifiedInverse for Matrix<Bounds, R, C, S> {
        type Output = DMatrix<Bounds>;

        fn verified_inverse(
            &self,
            precision: usize,
        ) -> Result<Verification<Self::Output>, VerificationError> {
            let (n, m) = self.shape();
            kernel::inverse((n, m), self, precision, |data| {
                Ok(DMatrix::from_vec(n, m, data))
            })
        }
    }

    impl<R: Dim, C: Dim, S: Storage<Bounds, R, C>, N: Dim, B: Storage<Bounds, N, U1>>
        VerifiedSolve<Vector<Bounds, N, B>> for Matrix<Bounds, R, C, S>
    {
        type Output = DVector<Bounds>;

        fn verified_solve(
            &self,
            rhs: &Vector<Bounds, N, B>,
            precision: usize,
        ) -> Result<Verification<Self::Output>, VerificationError> {
            kernel::verify(self.shape(), self, rhs.iter(), precision, DVector::from_vec)
        }
    }
}

pub(crate) mod component;
pub(crate) mod correction;
