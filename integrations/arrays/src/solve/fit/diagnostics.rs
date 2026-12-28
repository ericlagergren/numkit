//! Exact leverage and leave-one-out errors for a full-rank penalized fit.

use super::{ExactRidge, Rational, RidgeError, RidgeFit};

/// A single row of a [`RidgeDiagnostics`] report.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RidgeRow {
    /// Observed response minus its fitted value.
    pub residual: Rational,
    /// Diagonal element of the smoother matrix, between zero and one.
    pub leverage: Rational,
    /// Prediction residual at this row after deleting its entire weight.
    /// This is `None` if the remaining fit has no unique minimizer.
    pub leave_one_out_residual: Option<Rational>,
}

/// Fit, leverage and prediction diagnostics in exact rational arithmetic.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RidgeDiagnostics<V> {
    /// Fit to all positive-weight rows.
    pub fit: RidgeFit<V>,
    /// One entry per input row, including zero weights, in logical order.
    pub rows: Vec<RidgeRow>,
    /// Sum of the leverages, or trace of the smoother matrix.
    pub effective_degrees_of_freedom: Rational,
    /// Sum of squared leave-one-out residuals with the original weights.
    /// This is `None` if any deletion makes the fit nonunique.
    pub weighted_press: Option<Rational>,
}

/// Diagnose a ridge or ordinary least-squares fit with one exact inverse.
///
/// Use zero penalties for ordinary least squares. Deletion removes the
/// **entire** weight of a row without rescaling any weights or penalties.
/// A zero-weight row has zero leverage and its deletion leaves the fit
/// unchanged. A leverage of one means deletion destroys uniqueness.
/// The fit remains available in that case.
///
/// With n rows and p predictors, the work is O(np² + p³) rational
/// operations plus O(n) for the residuals. Storage is O(n + p²).
/// Rational bit lengths can grow. The fit-only entry points in
/// [`ExactRidge`] avoid the inverse and per-row storage.
pub trait ExactRidgeDiagnostics<Rhs>: ExactRidge<Rhs> {
    /// Compute diagnostics with unit weights.
    ///
    /// # Errors
    ///
    /// As for [`ExactRidge::exact_ridge`], including capacity failure
    /// when reserving the additional diagnostic workspace.
    fn exact_ridge_diagnostics(
        &self,
        rhs: &Rhs,
        penalties: &[Rational],
    ) -> Result<RidgeDiagnostics<Self::Coefficients>, RidgeError>;

    /// Compute diagnostics with nonnegative row weights and penalties.
    ///
    /// # Errors
    ///
    /// As for [`ExactRidge::exact_weighted_ridge`], including capacity
    /// failure when reserving the additional diagnostic workspace.
    fn exact_weighted_ridge_diagnostics<'a>(
        &self,
        rhs: &Rhs,
        weights: impl IntoIterator<Item = &'a Rational, IntoIter: ExactSizeIterator>,
        penalties: &[Rational],
    ) -> Result<RidgeDiagnostics<Self::Coefficients>, RidgeError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
fn diagnose<'a, 'b, V: core::ops::Index<usize, Output = Rational>>(
    (rows, cols): (usize, usize),
    x: &impl core::ops::Index<(usize, usize), Output = Rational>,
    y: impl ExactSizeIterator<Item = &'a Rational>,
    weights: impl ExactSizeIterator<Item = &'b Rational>,
    penalties: &[Rational],
    vector: impl FnOnce(Vec<Rational>) -> V,
) -> Result<RidgeDiagnostics<V>, RidgeError> {
    use super::{FitError, normal};
    normal::validate_penalties(cols, penalties)?;
    normal::lengths(rows, y.len(), weights.len()).map_err(RidgeError::Fit)?;
    let capacity = |_| RidgeError::Fit(FitError::Capacity);
    let mut samples = Vec::new();
    samples.try_reserve_exact(rows).map_err(capacity)?;
    samples.extend(y.zip(weights));
    let mut inverse = Vec::new();
    let fit = normal::fit(
        (rows, cols),
        x,
        samples.iter().map(|&(v, _)| v),
        samples.iter().map(|&(_, w)| w),
        penalties,
        Some(&mut inverse),
        vector,
    )
    .map_err(RidgeError::Fit)?;

    let mut reports = Vec::new();
    reports.try_reserve_exact(rows).map_err(capacity)?;
    let mut effective = Rational::ZERO;
    let mut press = Some(Rational::ZERO);
    for (i, (observed, weight)) in samples.into_iter().enumerate() {
        let prediction: Rational = (0..cols).map(|j| &x[(i, j)] * &fit.coefficients[j]).sum();
        let residual = observed - prediction;
        let mut leverage = Rational::ZERO;
        if *weight != Rational::ZERO {
            for (j, row) in inverse.iter().enumerate() {
                let projected: Rational = row.iter().enumerate().map(|(k, v)| v * &x[(i, k)]).sum();
                leverage += &x[(i, j)] * projected;
            }
            leverage *= weight;
        }
        effective += &leverage;
        // A = XᵀWX + diag λ is positive definite. Removing row i
        // subtracts wᵢ xᵢ xᵢᵀ, preserving positive semidefiniteness.
        // The determinant becomes det(A)(1−hᵢ), so hᵢ=1 is exactly
        // rank loss. Otherwise a rank-one solve gives eᵢ/(1−hᵢ).
        let deleted = if leverage == Rational::ONE {
            press = None;
            None
        } else {
            let error = &residual / (Rational::ONE - &leverage);
            if let Some(total) = &mut press {
                *total += weight * &error * &error;
            }
            Some(error)
        };
        reports.push(RidgeRow {
            residual,
            leverage,
            leave_one_out_residual: deleted,
        });
    }
    Ok(RidgeDiagnostics {
        fit,
        rows: reports,
        effective_degrees_of_freedom: effective,
        weighted_press: press,
    })
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
macro_rules! methods {
    ($rhs:ty,$make:path) => {
        fn exact_ridge_diagnostics(
            &self,
            rhs: &$rhs,
            penalties: &[Rational],
        ) -> Result<RidgeDiagnostics<Self::Coefficients>, RidgeError> {
            let unit = Rational::ONE;
            self.exact_weighted_ridge_diagnostics(
                rhs,
                core::iter::repeat_n(&unit, self.nrows()),
                penalties,
            )
        }
        fn exact_weighted_ridge_diagnostics<'a>(
            &self,
            rhs: &$rhs,
            weights: impl IntoIterator<Item = &'a Rational, IntoIter: ExactSizeIterator>,
            penalties: &[Rational],
        ) -> Result<RidgeDiagnostics<Self::Coefficients>, RidgeError> {
            diagnose(
                (self.nrows(), self.ncols()),
                self,
                rhs.iter(),
                weights.into_iter(),
                penalties,
                $make,
            )
        }
    };
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, ArrayBase, Data, Ix1, Ix2};

    use super::{ExactRidgeDiagnostics, Rational, RidgeDiagnostics, RidgeError, diagnose};

    impl<S: Data<Elem = Rational>, B: Data<Elem = Rational>>
        ExactRidgeDiagnostics<ArrayBase<B, Ix1>> for ArrayBase<S, Ix2>
    {
        methods!(ArrayBase<B,Ix1>,Array1::from_vec);
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DVector, Dim, Matrix, Storage, U1, Vector};

    use super::{ExactRidgeDiagnostics, Rational, RidgeDiagnostics, RidgeError, diagnose};

    impl<R: Dim, C: Dim, S: Storage<Rational, R, C>, N: Dim, B: Storage<Rational, N, U1>>
        ExactRidgeDiagnostics<Vector<Rational, N, B>> for Matrix<Rational, R, C, S>
    {
        methods!(Vector<Rational,N,B>,DVector::from_vec);
    }
}
