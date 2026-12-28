//! Ordered eigenvalue enclosures for symmetric interval matrices.

use numkit::{Decimal, Interval};

use super::{EigenError, Eigenpairs};

/// Result of [`VerifiedSymmetricEigenvalues::verified_symmetric_eigenvalues`].
#[derive(Debug, Clone)]
pub enum EigenvalueVerification<M> {
    /// Bounds valid for every symmetric matrix in the input intervals.
    Certified {
        /// Interval i encloses eigenvalue i in nondecreasing order,
        /// counting multiplicities. Neighboring intervals can overlap.
        values: Vec<Interval<Decimal>>,
        /// Uniform bound on eigenvalue movement from the rounded
        /// midpoint matrix to any admissible symmetric matrix.
        input_radius: Decimal,
        /// Uniform error bound for the rounded midpoint eigenvalues
        /// before adding input uncertainty and rounding the endpoints.
        solver_radius: Decimal,
        /// Approximate midpoint eigenpairs and exact residual diagnostics.
        /// This certificate gives no error bound for individual vectors.
        approximation: Eigenpairs<M>,
    },
    /// The computed orthogonality bound did not prove invertibility.
    Unresolved {
        /// Upper bound on the spectral norm of Vᵀ V − I, at least one.
        defect: Decimal,
        /// Approximate midpoint eigenpairs. Increasing precision can help.
        approximation: Eigenpairs<M>,
    },
}

/// Ordered real eigenvalues for symmetric matrices of `Interval<Decimal>`.
pub trait VerifiedSymmetricEigenvalues {
    /// Owned matrix of approximate midpoint eigenvectors.
    type Vectors;

    /// Require identical intervals in transposed positions. Cover each
    /// symmetric choice, where both positions use the same scalar value.
    /// The empty matrix has a certified empty spectrum.
    ///
    /// Run [`crate::DecimalSymmetricEigen`] on the rounded midpoint matrix
    /// with nearest-even rounding at `precision` digits. The tolerance
    /// and sweep budget control only the iteration. Verify the sorted
    /// eigenvalues against the original intervals using the exact residual
    /// and orthogonality diagnostics of the rounded eigenpairs. Round each
    /// enclosure endpoint outward to `precision` digits.
    ///
    /// # Errors
    ///
    /// Rejects mismatched intervals, nonsquare inputs, order above 16,
    /// precision outside 1 through 512 and more than 64 sweeps. Nonzero
    /// endpoints and the nonnegative finite tolerance must have at most
    /// 512 digits and absolute adjusted exponent at most 512. Propagates
    /// arithmetic limits and nonconvergence from the midpoint solve.
    fn verified_symmetric_eigenvalues(
        &self,
        tolerance: &Decimal,
        max_sweeps: usize,
        precision: usize,
    ) -> Result<EigenvalueVerification<Self::Vectors>, EigenError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod verify {
    use core::ops::Index;

    use numkit::{Context, Rounding, Status};

    use super::{Decimal, EigenError as Error, Eigenpairs, EigenvalueVerification, Interval};
    use crate::eigen::kernel;

    fn finite(x: Decimal, cx: &Context) -> Result<Decimal, Error> {
        if !x.is_finite() || cx.status().intersects(Status::UNDERFLOW | Status::OVERFLOW) {
            return Err(Error::Arithmetic(cx.status()));
        }
        Ok(x)
    }

    // Clamp to the actual interval even when the rounded mean falls
    // outside it. If cancellation produces a center too small for Jacobi,
    // the endpoints straddle zero and zero is an admissible replacement.
    fn center(lo: &Decimal, hi: &Decimal, cx: &mut Context) -> Result<Decimal, Error> {
        if lo == hi {
            return Ok(lo.clone());
        }
        let m = cx
            .mean(&[lo.clone(), hi.clone()])
            .map_err(|_| Error::Limit)?;
        let m = finite(m, cx)?;
        if &m < lo {
            Ok(lo.clone())
        } else if &m > hi {
            Ok(hi.clone())
        } else if m.is_zero() || m.adjusted() < -512 {
            Ok(Decimal::ZERO)
        } else {
            kernel::input(&m)
        }
    }

    pub(super) fn compute<M>(
        (n, cols): (usize, usize),
        matrix: &impl Index<(usize, usize), Output = Interval<Decimal>>,
        tolerance: &Decimal,
        max_sweeps: usize,
        precision: usize,
        wrap: impl FnOnce(Vec<Decimal>) -> Result<M, Error>,
    ) -> Result<EigenvalueVerification<M>, Error> {
        let mut cx = Context::new(precision).map_err(|_| Error::Limit)?;
        let t = kernel::parameters((n, cols), tolerance, max_sweeps, &cx)?;
        let mut up = Context::new(precision + 12)
            .map_err(|_| Error::Limit)?
            .with_rounding(Rounding::Ceiling);
        let mut a = Vec::with_capacity(n * n);
        let mut input_radius = Decimal::ZERO;
        for i in 0..n {
            let mut row = Decimal::ZERO;
            for j in 0..n {
                let x = &matrix[(i, j)];
                if j < i && x != &matrix[(j, i)] {
                    return Err(Error::NotSymmetric { row: i, column: j });
                }
                let (lo, hi) = x.as_bounds();
                let (lo, hi) = (kernel::input(lo)?, kernel::input(hi)?);
                let m = center(&lo, &hi, &mut cx)?;
                // Include any center rounding. Half the width can be too small.
                let left = finite(up.sub(&m, &lo), &up)?;
                let right = finite(up.sub(&hi, &m), &up)?;
                let distance = if left > right { left } else { right };
                row = finite(up.add(&row, &distance), &up)?;
                a.push(m);
            }
            if row > input_radius {
                input_radius = row;
            }
        }
        let approximation = kernel::solve(n, &a, &t, max_sweeps, &mut cx, wrap)?;
        certify(approximation, input_radius, cx, up)
    }

    fn certify<M>(
        approximation: Eigenpairs<M>,
        input_radius: Decimal,
        cx: Context,
        mut up: Context,
    ) -> Result<EigenvalueVerification<M>, Error> {
        let n = Decimal::from(u32::try_from(approximation.values.len()).map_err(|_| Error::Limit)?);
        let defect = finite(up.mul(&n, &approximation.max_orthogonality_error), &up)?;
        if defect >= Decimal::ONE {
            return Ok(EigenvalueVerification::Unresolved {
                defect,
                approximation,
            });
        }
        // V = UP, R = A₀V − VD. For B = UᵀA₀U − D the symmetric part
        // of UᵀR is (BP + PB)/2. Evaluate on a unit eigenvector of B:
        // |λ| λ_min(P) ≤ ‖R‖₂ ≤ n max |R|. Weyl orders the eigenvalues.
        let mut down = up.with_rounding(Rounding::Floor);
        let gap = finite(down.sub(&Decimal::ONE, &defect), &down)?;
        // Context::sqrt always uses ties to even. The divisor needs a
        // proven lower bound even when the nearest root rounds upward.
        let sigma = finite(down.sqrt_round(&gap, Rounding::Floor), &down)?;
        let residual = finite(up.mul(&n, &approximation.max_residual), &up)?;
        let solver_radius = finite(up.div(&residual, &sigma), &up)?;
        let radius = finite(up.add(&input_radius, &solver_radius), &up)?;
        let mut lower = cx.with_rounding(Rounding::Floor);
        let mut upper = cx.with_rounding(Rounding::Ceiling);
        let mut values = Vec::with_capacity(approximation.values.len());
        for d in &approximation.values {
            let lo = finite(lower.sub(d, &radius), &lower)?;
            let hi = finite(upper.add(d, &radius), &upper)?;
            values.push(
                Interval::new(lo, hi).map_err(|_| Error::Arithmetic(Status::INVALID_OPERATION))?,
            );
        }
        Ok(EigenvalueVerification::Certified {
            values,
            input_radius,
            solver_radius,
            approximation,
        })
    }
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, ArrayBase, Data, Ix2};

    use super::{
        Decimal, EigenError, EigenvalueVerification, Interval, VerifiedSymmetricEigenvalues, verify,
    };

    impl<S: Data<Elem = Interval<Decimal>>> VerifiedSymmetricEigenvalues for ArrayBase<S, Ix2> {
        type Vectors = Array2<Decimal>;

        fn verified_symmetric_eigenvalues(
            &self,
            tolerance: &Decimal,
            max_sweeps: usize,
            precision: usize,
        ) -> Result<EigenvalueVerification<Self::Vectors>, EigenError> {
            verify::compute(self.dim(), self, tolerance, max_sweeps, precision, |v| {
                Array2::from_shape_vec(self.dim(), v).map_err(|_| EigenError::Limit)
            })
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Dim, Matrix, Storage};

    use super::{
        Decimal, EigenError, EigenvalueVerification, Interval, VerifiedSymmetricEigenvalues, verify,
    };

    impl<R: Dim, C: Dim, S: Storage<Interval<Decimal>, R, C>> VerifiedSymmetricEigenvalues
        for Matrix<Interval<Decimal>, R, C, S>
    {
        type Vectors = DMatrix<Decimal>;

        fn verified_symmetric_eigenvalues(
            &self,
            tolerance: &Decimal,
            max_sweeps: usize,
            precision: usize,
        ) -> Result<EigenvalueVerification<Self::Vectors>, EigenError> {
            verify::compute(self.shape(), self, tolerance, max_sweeps, precision, |v| {
                Ok(DMatrix::from_row_iterator(self.nrows(), self.ncols(), v))
            })
        }
    }
}
