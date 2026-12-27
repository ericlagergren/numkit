//! Full column rank linear regression over exact ratios.

use core::fmt;

use numkit::Rational;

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

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod normal {
    use core::ops::Index;

    use super::{
        super::{SolveError, elimination},
        FitError, LeastSquaresFit, Rational,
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

    pub(super) fn fit<'a, 'b, V>(
        (rows, cols): (usize, usize),
        x: &impl Index<(usize, usize), Output = Rational>,
        y: impl ExactSizeIterator<Item = &'a Rational>,
        weights: impl ExactSizeIterator<Item = &'b Rational>,
        vector: impl FnOnce(Vec<Rational>) -> V,
    ) -> Result<LeastSquaresFit<V>, FitError> {
        if rows != y.len() || rows != weights.len() {
            return Err(FitError::Length {
                rows,
                responses: y.len(),
                weights: weights.len(),
            });
        }
        if cols > rows {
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
        if active_rows < cols {
            return Err(FitError::RankDeficient);
        }
        let coefficients =
            elimination::solve((cols, cols), &gram, rhs.iter()).map_err(|e| match e {
                SolveError::Singular { .. } => FitError::RankDeficient,
                _ => FitError::Capacity,
            })?;
        // At the optimum XᵀWXβ = XᵀWy. Eliminate the quadratic term
        // from the objective to avoid replaying the input.
        for (b, v) in coefficients.iter().zip(rhs) {
            yy -= b * v;
        }
        Ok(LeastSquaresFit {
            coefficients: vector(coefficients),
            residual_sum_squares: yy,
            active_rows,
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
                $make,
            )
        }
    };
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, ArrayBase, Data, Ix1, Ix2};

    use super::{ExactLeastSquares, FitError, LeastSquaresFit, Rational, normal};

    impl<S: Data<Elem = Rational>, B: Data<Elem = Rational>> ExactLeastSquares<ArrayBase<B, Ix1>>
        for ArrayBase<S, Ix2>
    {
        methods!(ArrayBase<B,Ix1>,Array1<Rational>,Array1::from_vec);
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DVector, Dim, Matrix, Storage, U1, Vector};

    use super::{ExactLeastSquares, FitError, LeastSquaresFit, Rational, normal};

    impl<R: Dim, C: Dim, S: Storage<Rational, R, C>, N: Dim, B: Storage<Rational, N, U1>>
        ExactLeastSquares<Vector<Rational, N, B>> for Matrix<Rational, R, C, S>
    {
        methods!(Vector<Rational,N,B>,DVector<Rational>,DVector::from_vec);
    }
}
