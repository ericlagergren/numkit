//! Least squares and diagonal ridge regression over exact ratios.

use core::fmt;

use numkit::Rational;

mod diagnostics;
pub use diagnostics::{ExactRidgeDiagnostics, RidgeDiagnostics, RidgeRow};

/// An exact fit to all columns of a design matrix.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LeastSquaresFit<V> {
    /// Coefficients in design-column order. Include a column of ones
    /// in the design when the model requires an intercept.
    pub coefficients: V,
    /// Sum of the squared residuals, each multiplied by its row weight.
    pub residual_sum_squares: Rational,
    /// Count of positive weights, irrespective of their magnitude.
    pub active_rows: usize,
}

/// Input validation and workspace failures for [`ExactLeastSquares`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FitError {
    /// A response or weight count differs from the row count.
    Length {
        /// Number of design rows.
        rows: usize,
        /// Number of responses.
        responses: usize,
        /// Number of weights.
        weights: usize,
    },
    /// The first negative weight, in zero-based input order.
    NegativeWeight(usize),
    /// No unique coefficient vector exists on the positive-weight rows.
    RankDeficient,
    /// The dense workspace is too large.
    Capacity,
}

impl fmt::Display for FitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Length {
                rows,
                responses,
                weights,
            } => write!(f, "{rows} rows, {responses} responses, {weights} weights"),
            Self::NegativeWeight(index) => write!(f, "negative weight on row {index}"),
            Self::RankDeficient => f.write_str("design does not have full column rank"),
            Self::Capacity => f.write_str("cannot reserve regression workspace"),
        }
    }
}
impl core::error::Error for FitError {}

/// Fit one response to multiple predictors using exact rational arithmetic.
///
/// The design is used as supplied, with no implicit intercept. The
/// normal equations use O(p²) rational storage for p columns. No precision
/// is lost by forming the Gram matrix, though rational components can grow.
pub trait ExactLeastSquares<Rhs> {
    /// Owned coefficient vector of the selected matrix library.
    type Coefficients;

    /// Minimize the sum of squared residuals with unit weights.
    ///
    /// # Errors
    ///
    /// Rejects incompatible dimensions, dependent columns and allocation
    /// failures for the dense workspace.
    fn exact_least_squares(
        &self,
        rhs: &Rhs,
    ) -> Result<LeastSquaresFit<Self::Coefficients>, FitError>;

    /// Minimize Σ wᵢ (xᵢᵀβ − yᵢ)² with nonnegative weights. Zero weights
    /// omit their rows. Integer weights are equivalent to repeated rows.
    ///
    /// # Errors
    ///
    /// Checks lengths before weights. Rejects negative weights, a loss
    /// of column rank and allocation failures for the dense workspace.
    fn exact_weighted_least_squares<'a>(
        &self,
        rhs: &Rhs,
        weights: impl IntoIterator<Item = &'a Rational, IntoIter: ExactSizeIterator>,
    ) -> Result<LeastSquaresFit<Self::Coefficients>, FitError>;
}

/// A unique minimizer of a diagonally penalized sum of squared residuals.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RidgeFit<V> {
    /// Coefficients in design-column order, without an implicit intercept.
    pub coefficients: V,
    /// Sum of squared residuals weighted by the supplied row weights.
    pub residual_sum_squares: Rational,
    /// Sum of each squared coefficient times its column penalty.
    pub penalty: Rational,
    /// Number of rows with positive weight.
    pub active_rows: usize,
}

impl<V> RidgeFit<V> {
    /// Exact value minimized by the fit, without normalization.
    pub fn objective(&self) -> Rational {
        &self.residual_sum_squares + &self.penalty
    }
}

/// Failures specific to the penalty vector, or a least-squares fit failure.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RidgeError {
    /// A penalty must be supplied for each column, including an intercept.
    PenaltyCount {
        /// Number of columns in the design matrix.
        columns: usize,
        /// Number of penalties supplied.
        penalties: usize,
    },
    /// The first negative penalty, in zero-based column order.
    NegativePenalty(usize),
    /// A response or weight error, capacity limit or singular penalized system.
    Fit(FitError),
}

impl fmt::Display for RidgeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::PenaltyCount { columns, penalties } => {
                write!(f, "{columns} columns, {penalties} penalties")
            }
            Self::NegativePenalty(index) => write!(f, "negative penalty on column {index}"),
            Self::Fit(FitError::RankDeficient) => {
                f.write_str("penalized system has no unique minimizer")
            }
            Self::Fit(err) => err.fmt(f),
        }
    }
}

impl core::error::Error for RidgeError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        if let Self::Fit(error) = self {
            Some(error)
        } else {
            None
        }
    }
}

/// Exact rational ridge regression with one nonnegative penalty per column.
///
/// For row weights w and penalties λ, minimize Σᵢ wᵢ(xᵢᵀβ − yᵢ)² +
/// Σⱼ λⱼ βⱼ². No centering or normalization is applied. Include a
/// column of ones with zero penalty for an unpenalized intercept.
/// The columns with zero penalty must be linearly independent on the
/// positive-weight rows. Other columns may be redundant. All-positive
/// penalties give a unique fit even with no active rows.
pub trait ExactRidge<Rhs>: ExactLeastSquares<Rhs> {
    /// Use unit row weights. The penalty vector follows design-column order.
    ///
    /// # Errors
    ///
    /// Rejects a mismatched or negative penalty, incompatible dimensions,
    /// nonunique coefficients or failure to reserve dense workspace.
    fn exact_ridge(
        &self,
        rhs: &Rhs,
        penalties: &[Rational],
    ) -> Result<RidgeFit<Self::Coefficients>, RidgeError>;

    /// Fit with nonnegative row weights. Zero-weight rows contribute
    /// nothing. To preserve the fit when scaling every row weight by a
    /// positive factor, also multiply every penalty by that factor.
    ///
    /// # Errors
    ///
    /// Checks penalty count and signs before fitting. Also rejects
    /// incompatible dimensions, negative weights, a singular penalized
    /// system or failure to reserve dense workspace.
    fn exact_weighted_ridge<'a>(
        &self,
        rhs: &Rhs,
        weights: impl IntoIterator<Item = &'a Rational, IntoIter: ExactSizeIterator>,
        penalties: &[Rational],
    ) -> Result<RidgeFit<Self::Coefficients>, RidgeError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod normal {
    use core::ops::Index;

    use super::{
        super::{SolveError, elimination},
        FitError, Rational, RidgeError, RidgeFit,
    };

    /// Build only the lower triangle. Elimination reads both triangles
    /// through this symmetric view.
    struct Gram {
        values: Vec<Rational>,
    }
    impl Index<(usize, usize)> for Gram {
        type Output = Rational;
        fn index(&self, (i, j): (usize, usize)) -> &Self::Output {
            let k = i.max(j);
            &self.values[k * (k + 1) / 2 + i.min(j)]
        }
    }

    pub(super) fn validate_penalties(
        columns: usize,
        penalties: &[Rational],
    ) -> Result<(), RidgeError> {
        if penalties.len() != columns {
            return Err(RidgeError::PenaltyCount {
                columns,
                penalties: penalties.len(),
            });
        }
        if let Some(i) = penalties.iter().position(Rational::is_sign_negative) {
            return Err(RidgeError::NegativePenalty(i));
        }
        Ok(())
    }

    pub(super) fn lengths(rows: usize, responses: usize, weights: usize) -> Result<(), FitError> {
        if responses != rows || weights != rows {
            return Err(FitError::Length {
                rows,
                responses,
                weights,
            });
        }
        Ok(())
    }

    fn solve_error(e: SolveError) -> FitError {
        match e {
            SolveError::Singular { .. } => FitError::RankDeficient,
            _ => FitError::Capacity,
        }
    }

    // Only diagnostics need the inverse. Keep a single elimination
    // by using it for the coefficients and the leverages.
    fn invert(gram: &Gram, n: usize) -> Result<Vec<Vec<Rational>>, FitError> {
        let len = n.checked_mul(n).ok_or(FitError::Capacity)?;
        // The elimination workspace augments this square matrix
        // by adding the identity on its right.
        len.checked_mul(2).ok_or(FitError::Capacity)?;
        let mut matrix = Vec::new();
        matrix
            .try_reserve_exact(len)
            .map_err(|_| FitError::Capacity)?;
        for i in 0..n {
            matrix.extend((0..n).map(|j| gram[(i, j)].clone()));
        }
        elimination::inverse(&matrix, n).map_err(solve_error)
    }

    pub(super) fn fit<'a, 'b, V>(
        (rows, cols): (usize, usize),
        x: &impl Index<(usize, usize), Output = Rational>,
        y: impl ExactSizeIterator<Item = &'a Rational>,
        weights: impl ExactSizeIterator<Item = &'b Rational>,
        penalties: &[Rational],
        inverse: Option<&mut Vec<Vec<Rational>>>,
        vector: impl FnOnce(Vec<Rational>) -> V,
    ) -> Result<RidgeFit<V>, FitError> {
        lengths(rows, y.len(), weights.len())?;
        // An empty slice represents ordinary least squares. The ridge
        // caller checks for one nonnegative entry per design column.
        // A null vector must vanish in every positively penalized
        // coordinate, leaving only the free columns to identify.
        let free = cols - penalties.iter().filter(|p| **p != Rational::ZERO).count();
        if free > rows {
            return Err(FitError::RankDeficient);
        }
        let len = cols
            .checked_add(1)
            .and_then(|n| cols.checked_mul(n))
            .ok_or(FitError::Capacity)?
            / 2;
        let zeros = |n| -> Result<Vec<Rational>, FitError> {
            let mut values = Vec::new();
            values
                .try_reserve_exact(n)
                .map_err(|_| FitError::Capacity)?;
            values.resize(n, Rational::ZERO);
            Ok(values)
        };
        let mut gram = Gram {
            values: zeros(len)?,
        };
        let mut rhs = zeros(cols)?;
        let mut yy = Rational::ZERO;
        let mut active_rows = 0;
        for (i, (target, w)) in y.zip(weights).enumerate() {
            if w.is_sign_negative() {
                return Err(FitError::NegativeWeight(i));
            }
            if *w == Rational::ZERO {
                continue;
            }
            active_rows += 1;
            yy += target * w * target;
            for (j, b) in rhs.iter_mut().enumerate() {
                let wx = w * &x[(i, j)];
                *b += &wx * target;
                let start = j * (j + 1) / 2;
                for k in 0..=j {
                    gram.values[start + k] += &wx * &x[(i, k)];
                }
            }
        }
        if active_rows < free {
            return Err(FitError::RankDeficient);
        }
        // Adding the diagonal is equivalent to appending p unit
        // design rows with response zero and respective weights λ.
        for (j, lambda) in penalties.iter().enumerate() {
            gram.values[j * (j + 1) / 2 + j] += lambda;
        }
        let coefficients = if let Some(out) = inverse {
            *out = invert(&gram, cols)?;
            let mut beta = zeros(cols)?;
            for (row, coefficient) in out.iter().zip(&mut beta) {
                *coefficient = row.iter().zip(&rhs).map(|(a, b)| a * b).sum();
            }
            beta
        } else {
            elimination::solve((cols, cols), &gram, rhs.iter()).map_err(solve_error)?
        };
        // At the optimum (XᵀWX + diag λ)β = XᵀWy, so yᵀWy − βᵀXᵀWy
        // equals the entire objective. Deduct the penalty to recover
        // just the data residual, without replaying the input.
        for (b, v) in coefficients.iter().zip(rhs) {
            yy -= b * v;
        }
        let mut penalty = Rational::ZERO;
        for (b, lambda) in coefficients.iter().zip(penalties) {
            if *lambda != Rational::ZERO {
                penalty += lambda * b * b;
            }
        }
        Ok(RidgeFit {
            coefficients: vector(coefficients),
            residual_sum_squares: yy - &penalty,
            active_rows,
            penalty,
        })
    }
}

/// Share the two entry points between owned and strided matrix representations.
#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
macro_rules! methods {
    ($rhs:ty,$vector:ty,$make:path) => {
        type Coefficients = $vector;
        fn exact_least_squares(
            &self,
            rhs: &$rhs,
        ) -> Result<LeastSquaresFit<Self::Coefficients>, FitError> {
            let unit = Rational::ONE;
            self.exact_weighted_least_squares(rhs, core::iter::repeat_n(&unit, self.nrows()))
        }
        fn exact_weighted_least_squares<'a>(
            &self,
            rhs: &$rhs,
            weights: impl IntoIterator<Item = &'a Rational, IntoIter: ExactSizeIterator>,
        ) -> Result<LeastSquaresFit<Self::Coefficients>, FitError> {
            normal::fit(
                (self.nrows(), self.ncols()),
                self,
                rhs.iter(),
                weights.into_iter(),
                &[],
                None,
                $make,
            )
            .map(|fit| LeastSquaresFit {
                coefficients: fit.coefficients,
                active_rows: fit.active_rows,
                residual_sum_squares: fit.residual_sum_squares,
            })
        }
    };
}

/// Share validation and fitting for owned and strided ridge inputs.
#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
macro_rules! ridge_methods {
    ($rhs:ty,$make:path) => {
        fn exact_ridge(
            &self,
            rhs: &$rhs,
            penalties: &[Rational],
        ) -> Result<RidgeFit<Self::Coefficients>, RidgeError> {
            let unit = Rational::ONE;
            self.exact_weighted_ridge(rhs, core::iter::repeat_n(&unit, self.nrows()), penalties)
        }
        fn exact_weighted_ridge<'a>(
            &self,
            rhs: &$rhs,
            weights: impl IntoIterator<Item = &'a Rational, IntoIter: ExactSizeIterator>,
            penalties: &[Rational],
        ) -> Result<RidgeFit<Self::Coefficients>, RidgeError> {
            normal::validate_penalties(self.ncols(), penalties)?;
            normal::fit(
                (self.nrows(), self.ncols()),
                self,
                rhs.iter(),
                weights.into_iter(),
                penalties,
                None,
                $make,
            )
            .map_err(RidgeError::Fit)
        }
    };
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, ArrayBase, Data, Ix1, Ix2};

    use super::{
        ExactLeastSquares, ExactRidge, FitError, LeastSquaresFit, Rational, RidgeError, RidgeFit,
        normal,
    };

    impl<S: Data<Elem = Rational>, B: Data<Elem = Rational>> ExactLeastSquares<ArrayBase<B, Ix1>>
        for ArrayBase<S, Ix2>
    {
        methods!(ArrayBase<B,Ix1>,Array1<Rational>,Array1::from_vec);
    }

    impl<S: Data<Elem = Rational>, B: Data<Elem = Rational>> ExactRidge<ArrayBase<B, Ix1>>
        for ArrayBase<S, Ix2>
    {
        ridge_methods!(ArrayBase<B,Ix1>,Array1::from_vec);
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DVector, Dim, Matrix, Storage, U1, Vector};

    use super::{
        ExactLeastSquares, ExactRidge, FitError, LeastSquaresFit, Rational, RidgeError, RidgeFit,
        normal,
    };

    impl<R: Dim, C: Dim, S: Storage<Rational, R, C>, N: Dim, B: Storage<Rational, N, U1>>
        ExactLeastSquares<Vector<Rational, N, B>> for Matrix<Rational, R, C, S>
    {
        methods!(Vector<Rational,N,B>,DVector<Rational>,DVector::from_vec);
    }

    impl<R: Dim, C: Dim, S: Storage<Rational, R, C>, N: Dim, B: Storage<Rational, N, U1>>
        ExactRidge<Vector<Rational, N, B>> for Matrix<Rational, R, C, S>
    {
        ridge_methods!(Vector<Rational,N,B>,DVector::from_vec);
    }
}
