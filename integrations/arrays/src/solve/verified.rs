//! Uniform enclosures for independent decimal interval systems.
use core::fmt;

use numkit::{ConversionError, Rational};

use super::SolveError;

/// Result of testing an entire family of square systems.
#[derive(Debug, Clone, PartialEq)]
pub enum Verification<V> {
    /// Every admissible matrix is nonsingular. Each admissible pair of
    /// matrix and right-hand side has a unique solution in `bounds`.
    Certified {
        /// Outward-rounded component intervals, including decimal rounding.
        bounds: V,
        /// Exact upper bound on the infinity norm of the iteration matrix.
        defect: Rational,
        /// Infinity-norm bound on displacement from the exact midpoint
        /// solution, before conversion to decimal intervals.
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

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod kernel {
    use core::ops::Index;

    use numkit::{Context, Decimal, Interval};

    use super::{super::elimination, Rational, SolveError, Verification, VerificationError};

    type Bounds = Interval<Decimal>;

    // Preflight powers of ten before conversion, including extreme quanta
    // on zeros which carry no magnitude.
    fn exact(x: &Decimal) -> Result<Rational, VerificationError> {
        if x.is_zero() {
            return Ok(Rational::ZERO);
        }
        if x.precision() > 1024 || x.adjusted() >= 1024 || x.scale() > 1024 {
            return Err(VerificationError::Limit);
        }
        Ok(x.to_rational()?)
    }

    fn split(x: &Bounds) -> Result<(Rational, Rational), VerificationError> {
        let (a, b) = x.as_bounds();
        let (lo, hi) = (exact(a)?, exact(b)?);
        let half = Rational::new(1, 2)?;
        Ok(((&lo + &hi) * &half, (hi - lo) * half))
    }

    // The elimination kernel stores the inverse by columns.
    fn apply(columns: &[Vec<Rational>], x: &[Rational]) -> Vec<Rational> {
        let mut product = vec![Rational::ZERO; x.len()];
        for (column, v) in columns.iter().zip(x) {
            for (sum, c) in product.iter_mut().zip(column) {
                *sum += c * v;
            }
        }
        product
    }

    fn absolute(x: &Rational) -> Rational {
        if x < &Rational::ZERO { -x } else { x.clone() }
    }

    fn max(values: &[Rational]) -> Rational {
        values.iter().max().cloned().unwrap_or(Rational::ZERO)
    }

    pub(super) fn verify<'a, V>(
        shape: (usize, usize),
        matrix: &impl Index<(usize, usize), Output = Bounds>,
        rhs: impl ExactSizeIterator<Item = &'a Bounds>,
        precision: usize,
        output: impl FnOnce(Vec<Bounds>) -> V,
    ) -> Result<Verification<V>, VerificationError> {
        elimination::dimensions(shape, Some(rhs.len())).map_err(VerificationError::System)?;
        let n = shape.0;
        if n > 32 || !(1..=4096).contains(&precision) {
            return Err(VerificationError::Limit);
        }
        let mut cx = Context::new(precision).map_err(|_| VerificationError::Limit)?;
        let mut mid = Vec::with_capacity(n * n);
        let mut radii = Vec::with_capacity(n);
        let mut row_sums = Vec::with_capacity(n);
        let mut b_mid = Vec::with_capacity(n);
        let mut residual = Vec::with_capacity(n);
        for (i, b) in rhs.enumerate() {
            let mut row_sum = Rational::ZERO;
            let mut row = Vec::with_capacity(n);
            for j in 0..n {
                let (m, r) = split(&matrix[(i, j)])?;
                mid.push(m);
                row_sum += &r;
                row.push(r);
            }
            radii.push(row);
            row_sums.push(row_sum);
            let (m, r) = split(b)?;
            b_mid.push(m);
            residual.push(r);
        }
        let mut inverse = match elimination::inverse(&mid, n) {
            Ok(inverse) => inverse,
            Err(SolveError::Singular { column }) => {
                return Ok(Verification::SingularMidpoint { column });
            }
            Err(error) => return Err(VerificationError::System(error)),
        };

        // R = mid(A)^-1, x = R mid(b). Since R mid(A) = I exactly,
        // |I - R A| <= |R| rad(A) for every admissible A.
        let x = apply(&inverse, &b_mid);
        for entry in inverse.iter_mut().flatten() {
            if *entry < Rational::ZERO {
                *entry = -&*entry;
            }
        }
        let growth = apply(&inverse, &row_sums);
        let defect = max(&growth);
        if defect >= Rational::ONE {
            return Ok(Verification::Unresolved { defect });
        }

        // |R(b - Ax)| <= |R| (rad(b) + rad(A) |x|) = z.
        // A solution differs from x by at most ||z||∞/(1-defect).
        let magnitude: Vec<_> = x.iter().map(absolute).collect();
        for (r, row) in residual.iter_mut().zip(radii) {
            for (a, v) in row.iter().zip(&magnitude) {
                *r += a * v;
            }
        }
        let z = apply(&inverse, &residual);
        let radius = max(&z).checked_div(&(Rational::ONE - &defect))?;
        let mut bounds = Vec::with_capacity(n);
        for ((center, growth), value) in x.iter().zip(growth).zip(z) {
            // Reapply the component bound once using the proven global radius.
            let r = value + growth * &radius;
            let lo = Bounds::from_rational(&(center - &r), &mut cx)?
                .into_bounds()
                .0;
            let hi = Bounds::from_rational(&(center + &r), &mut cx)?
                .into_bounds()
                .1;
            bounds.push(Bounds::new(lo, hi)?);
        }
        Ok(Verification::Certified {
            bounds: output(bounds),
            defect,
            radius,
        })
    }
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, ArrayBase, Data, Ix1, Ix2};
    use numkit::{Decimal, Interval};

    use super::{Verification, VerificationError, VerifiedSolve, kernel};

    type Bounds = Interval<Decimal>;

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
    use nalgebra::{DVector, Dim, Matrix, Storage, U1, Vector};
    use numkit::{Decimal, Interval};

    use super::{Verification, VerificationError, VerifiedSolve, kernel};

    type Bounds = Interval<Decimal>;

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
