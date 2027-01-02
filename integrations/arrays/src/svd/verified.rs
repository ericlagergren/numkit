//! Ordered singular value enclosures for rectangular interval matrices.

use numkit::{Decimal, Interval};

use super::{Svd, SvdError};

/// Uniform bounds for every matrix with entries in the input intervals.
#[derive(Debug, Clone)]
pub struct SingularValueBounds<M> {
    /// One interval per singular value in nonincreasing order, including
    /// multiplicities and any positions omitted by the compact solver.
    pub values: Vec<Interval<Decimal>>,
    /// Spectral norm bound on input variation from the rounded center.
    pub input_radius: Decimal,
    /// Spectral norm bound on the center reconstruction error.
    pub residual_radius: Decimal,
    /// Multiplicative bounds for the singular values of U diag(σ) Vᵀ
    /// relative to the retained σ. Includes both orthogonality defects.
    pub factor_bounds: Interval<Decimal>,
    /// Compact midpoint approximation with exact diagnostics.
    pub approximation: Svd<M>,
}

impl<M> SingularValueBounds<M> {
    /// Inclusive lower and upper bounds on the rank of every admissible
    /// matrix. Count positive lower and positive upper endpoints respectively.
    pub fn rank_bounds(&self) -> (usize, usize) {
        let positive = |x: &Decimal| usize::from(x > &Decimal::ZERO);
        self.values.iter().fold((0, 0), |(lo, hi), x| {
            let (l, h) = x.as_bounds();
            (lo + positive(l), hi + positive(h))
        })
    }
}

/// Verified singular values for rectangular matrices of `Interval<Decimal>`.
pub trait VerifiedSingularValues {
    /// Owned matrix for each approximate factor.
    type Vectors;

    /// Enclose all min(m, n) singular values, even if the compact
    /// midpoint approximation retains fewer. The input entries vary
    /// independently. The certificate uses the exact residual and both
    /// Gram diagnostics of [`crate::DecimalSvd`], with outward bounds for
    /// input variation and final rounding to `precision` significant digits.
    /// An empty dimension gives an empty spectrum and rank zero.
    ///
    /// # Errors
    ///
    /// Requires finite tolerance in [0, 1) and a finite nonnegative
    /// cutoff. Precision must be in `1..=Context::MAX_PRECISION`.
    /// Propagates arithmetic limits and nonconvergence of the midpoint SVD.
    fn verified_singular_values(
        &self,
        tolerance: &Decimal,
        cutoff: &Decimal,
        max_sweeps: usize,
        precision: usize,
    ) -> Result<SingularValueBounds<Self::Vectors>, SvdError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod verify {
    use core::ops::Index;

    use numkit::{Context, Rounding, Status};

    use super::{Decimal, Interval, SingularValueBounds, Svd, SvdError as Error};
    use crate::{
        spectral::{entry, finite},
        svd::kernel,
    };

    fn count(n: usize) -> Result<Decimal, Error> {
        Ok(Decimal::from(u64::try_from(n).map_err(|_| Error::Limit)?))
    }

    fn bounds(l: Decimal, h: Decimal) -> Result<Interval<Decimal>, Error> {
        Interval::new(l, h).map_err(|_| Error::Arithmetic(Status::INVALID_OPERATION))
    }

    pub(super) fn compute<M>(
        (m, n): (usize, usize),
        matrix: &impl Index<(usize, usize), Output = Interval<Decimal>>,
        tolerance: &Decimal,
        cutoff: &Decimal,
        max_sweeps: usize,
        precision: usize,
        wrap: impl Fn(usize, usize, Vec<Decimal>) -> Result<M, Error>,
    ) -> Result<SingularValueBounds<M>, Error> {
        let mut cx = Context::new(precision).map_err(|_| Error::Limit)?;
        let thresholds = kernel::parameters(tolerance, cutoff)?;
        let up_precision = precision.checked_add(16).ok_or(Error::Limit)?;
        let mut up = Context::new(up_precision)
            .map_err(|_| Error::Limit)?
            .with_rounding(Rounding::Ceiling);
        let len = m.checked_mul(n).ok_or(Error::Limit)?;
        let mut a = Vec::new();
        a.try_reserve_exact(len).map_err(|_| Error::Limit)?;
        let mut columns = Vec::new();
        columns.try_reserve_exact(n).map_err(|_| Error::Limit)?;
        columns.resize(n, Decimal::ZERO);
        let mut max_row = Decimal::ZERO;
        for i in 0..m {
            let mut row = Decimal::ZERO;
            for (j, col) in columns.iter_mut().enumerate() {
                let (lo, hi) = matrix[(i, j)].as_bounds();
                let (lo, hi) = (kernel::input(lo)?, kernel::input(hi)?);
                let (mid, distance) = entry(&lo, &hi, &mut cx, &mut up)?;
                row = finite(up.add(&row, &distance), &up)?;
                *col = finite(up.add(col, &distance), &up)?;
                a.push(mid);
            }
            if row > max_row {
                max_row = row;
            }
        }
        let max_col = columns
            .into_iter()
            .fold(Decimal::ZERO, |x, y| if x > y { x } else { y });
        // For rectangular perturbations use ‖E‖₂² ≤ ‖E‖₁ ‖E‖∞.
        let product = finite(up.mul(&max_col, &max_row), &up)?;
        let input_radius = finite(up.sqrt_round(&product, Rounding::Ceiling), &up)?;
        let approximation = kernel::solve((m, n), &a, thresholds, max_sweeps, &mut cx, wrap)?;
        certify((m, n), approximation, input_radius, cx, up)
    }

    // The Gram eigenvalues lie in [max(0, 1−e), 1+e] for defect bound
    // e. Apply the resulting norm inequalities first to U and then to V.
    fn factors<M>(s: &Svd<M>, up: &mut Context) -> Result<Interval<Decimal>, Error> {
        let r = count(s.singular_values.len())?;
        let mut down = up.with_rounding(Rounding::Floor);
        let (mut lo, mut hi) = (Decimal::ONE, Decimal::ONE);
        for error in [&s.max_u_orthogonality_error, &s.max_v_orthogonality_error] {
            let defect = finite(up.mul(&r, error), up)?;
            let a = if defect < Decimal::ONE {
                finite(down.sub(&Decimal::ONE, &defect), &down)?
            } else {
                Decimal::ZERO
            };
            let b = finite(up.add(&Decimal::ONE, &defect), up)?;
            lo = finite(down.mul(&lo, &a), &down)?;
            hi = finite(up.mul(&hi, &b), up)?;
        }
        bounds(
            finite(down.sqrt_round(&lo, Rounding::Floor), &down)?,
            finite(up.sqrt_round(&hi, Rounding::Ceiling), up)?,
        )
    }

    fn certify<M>(
        (m, n): (usize, usize),
        approximation: Svd<M>,
        input_radius: Decimal,
        cx: Context,
        mut up: Context,
    ) -> Result<SingularValueBounds<M>, Error> {
        let factor_bounds = factors(&approximation, &mut up)?;
        let (l, h) = factor_bounds.as_bounds();
        // Include omitted columns in the additive perturbation via the
        // exact reconstruction residual. The product has rank at most r
        // and zeros thereafter, even if the input has full rank.
        let mn = m.checked_mul(n).ok_or(Error::Limit)?;
        let scale = finite(up.sqrt_round(&count(mn)?, Rounding::Ceiling), &up)?;
        let residual_radius = finite(up.mul(&scale, &approximation.max_residual), &up)?;
        let radius = finite(up.add(&input_radius, &residual_radius), &up)?;
        let mut lower = cx.with_rounding(Rounding::Floor);
        let mut upper = cx.with_rounding(Rounding::Ceiling);
        let mut values = Vec::with_capacity(m.min(n));
        let negative_radius = -&radius;
        let zero = Decimal::ZERO;
        for i in 0..m.min(n) {
            let d = approximation.singular_values.get(i).unwrap_or(&zero);
            let lo = finite(lower.fma(d, l, &negative_radius), &lower)?;
            let hi = finite(upper.fma(d, h, &radius), &upper)?;
            let lo = if lo > Decimal::ZERO {
                lo
            } else {
                Decimal::ZERO
            };
            values.push(bounds(lo, hi)?);
        }
        Ok(SingularValueBounds {
            values,
            input_radius,
            residual_radius,
            factor_bounds,
            approximation,
        })
    }
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, ArrayBase, Data, Ix2};

    use super::{Decimal, Interval, SingularValueBounds, SvdError, VerifiedSingularValues, verify};

    impl<S: Data<Elem = Interval<Decimal>>> VerifiedSingularValues for ArrayBase<S, Ix2> {
        type Vectors = Array2<Decimal>;

        fn verified_singular_values(
            &self,
            tolerance: &Decimal,
            cutoff: &Decimal,
            max_sweeps: usize,
            precision: usize,
        ) -> Result<SingularValueBounds<Self::Vectors>, SvdError> {
            verify::compute(
                self.dim(),
                self,
                tolerance,
                cutoff,
                max_sweeps,
                precision,
                |m, n, v| Array2::from_shape_vec((m, n), v).map_err(|_| SvdError::Limit),
            )
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Dim, Matrix, Storage};

    use super::{Decimal, Interval, SingularValueBounds, SvdError, VerifiedSingularValues, verify};

    impl<R: Dim, C: Dim, S: Storage<Interval<Decimal>, R, C>> VerifiedSingularValues
        for Matrix<Interval<Decimal>, R, C, S>
    {
        type Vectors = DMatrix<Decimal>;

        fn verified_singular_values(
            &self,
            tolerance: &Decimal,
            cutoff: &Decimal,
            max_sweeps: usize,
            precision: usize,
        ) -> Result<SingularValueBounds<Self::Vectors>, SvdError> {
            verify::compute(
                self.shape(),
                self,
                tolerance,
                cutoff,
                max_sweeps,
                precision,
                |m, n, v| Ok(DMatrix::from_row_iterator(m, n, v)),
            )
        }
    }
}
