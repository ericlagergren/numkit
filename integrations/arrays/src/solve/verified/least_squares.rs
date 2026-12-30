//! Uniform bounds for real least-squares coefficients and optimal loss.
use core::fmt;

use numkit::{Decimal, Interval};

use super::{Verification, VerificationError};

/// Enclosures of all optimal fits to the supplied design and response.
#[derive(Debug, Clone, PartialEq)]
pub struct LeastSquaresEnclosure<V> {
    /// Coefficients in input column order, with no implicit intercept.
    pub coefficients: V,
    /// Enclosure of the minimum sum of squared residuals for each
    /// admissible design and response, including any row weights.
    pub residual_sum_squares: Interval<Decimal>,
}

/// Verify the unique least-squares fit for a real interval design.
pub trait VerifiedLeastSquares<Rhs> {
    /// Owned vector of interval coefficients in the input array library.
    type Coefficients;

    /// Enclose the minimizer of ‖Ax − b‖² and its loss for all independent
    /// choices of entries in the design and response. Use exact rational
    /// arithmetic and round the final endpoints outward to `precision`
    /// significant digits. Include a column of ones for an intercept.
    ///
    /// The verification refers to the normal matrix AᵀA. Certification
    /// proves full column rank throughout the family. A rank-deficient
    /// midpoint (including a wide design) gives [`Verification::SingularMidpoint`].
    /// A failed contraction test leaves the family unresolved. With no
    /// columns the coefficient vector is empty and the loss is bᵀb.
    ///
    /// # Errors
    ///
    /// Rejects response length mismatches and precision outside
    /// `1..=Context::MAX_PRECISION`. Arithmetic and workspace errors propagate.
    fn verified_least_squares(
        &self,
        rhs: &Rhs,
        precision: usize,
    ) -> Result<Verification<LeastSquaresEnclosure<Self::Coefficients>>, VerificationError>;
}

/// Invalid weighted least-squares inputs or a verification error.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum WeightedLeastSquaresError {
    /// The response or weight count differs from the design row count.
    Length {
        /// Number of design rows.
        rows: usize,
        /// Number of responses.
        responses: usize,
        /// Number of weight intervals.
        weights: usize,
    },
    /// A weight interval admits a negative value.
    NegativeWeight {
        /// First offending row in zero-based order.
        row: usize,
    },
    /// Input magnitude, workspace or arithmetic failure.
    Verification(VerificationError),
}

impl fmt::Display for WeightedLeastSquaresError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Length {
                rows,
                responses,
                weights,
            } => write!(f, "{rows} rows, {responses} responses, {weights} weights"),
            Self::NegativeWeight { row } => write!(f, "negative weight on row {row}"),
            Self::Verification(e) => e.fmt(f),
        }
    }
}

impl core::error::Error for WeightedLeastSquaresError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Verification(e) => Some(e),
            _ => None,
        }
    }
}

impl From<VerificationError> for WeightedLeastSquaresError {
    fn from(error: VerificationError) -> Self {
        Self::Verification(error)
    }
}

/// Certify weighted least squares for a family of real interval designs.
pub trait VerifiedWeightedLeastSquares<Rhs>: VerifiedLeastSquares<Rhs> {
    /// Bound every minimizer and optimal weighted sum of squared
    /// residuals for independent choices of design, response and
    /// nonnegative weights. A zero weight omits its row from the
    /// objective. All entries, including omitted rows, are validated.
    /// Certification proves full column rank on the positive-weight
    /// rows for every choice. See [`Verification`] for other outcomes.
    ///
    /// # Errors
    ///
    /// Rejects length mismatches, any weight interval with a negative
    /// endpoint, and unsupported input sizes. The row, column, endpoint
    /// and precision limits of [`VerifiedLeastSquares::verified_least_squares`]
    /// also apply here. Arithmetic errors propagate.
    fn verified_weighted_least_squares<'a>(
        &self,
        rhs: &Rhs,
        weights: impl IntoIterator<Item = &'a Interval<Decimal>, IntoIter: ExactSizeIterator>,
        precision: usize,
    ) -> Result<Verification<LeastSquaresEnclosure<Self::Coefficients>>, WeightedLeastSquaresError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod normal {
    use core::ops::Index;

    use numkit::{Context, Rational as Q};

    use super::{
        Decimal, Interval, LeastSquaresEnclosure, Verification, VerificationError,
        WeightedLeastSquaresError,
    };
    use crate::solve::{
        SolveError, elimination,
        verified::kernel::{absolute, apply, checked_context, max, split},
    };

    type Entry = Interval<Decimal>;

    struct Weight {
        mid: Q,
        radius: Q,
        lower: Q,
        upper: Q,
    }

    struct Row {
        mid: Vec<Q>,
        radii: Vec<Q>,
        response: Q,
        noise: Q,
        weight: Option<Weight>,
    }

    // G = MᵀCM and v = MᵀCd, with M, C and d the exact midpoints.
    // Absence of a weight represents a unit weight.
    fn normal_equations(rows: &[Row], n: usize) -> Result<(Vec<Q>, Vec<Q>), VerificationError> {
        let len = n.checked_mul(n).ok_or(VerificationError::Limit)?;
        let mut gram = Vec::new();
        gram.try_reserve_exact(len)
            .map_err(|_| VerificationError::Limit)?;
        gram.resize(len, Q::ZERO);
        let mut v = Vec::new();
        v.try_reserve_exact(n)
            .map_err(|_| VerificationError::Limit)?;
        v.resize(n, Q::ZERO);
        for row in rows {
            for (i, a) in row.mid.iter().enumerate() {
                let weighted;
                let factor = if let Some(w) = &row.weight {
                    weighted = &w.mid * a;
                    &weighted
                } else {
                    a
                };
                v[i] += factor * &row.response;
                for (j, b) in row.mid.iter().enumerate() {
                    gram[i * n + j] += factor * b;
                }
            }
        }
        Ok((gram, v))
    }

    struct Bounds {
        growth: Vec<Q>,
        forcing: Vec<Q>,
        distances: Vec<Q>,
        loss_upper: Q,
    }

    // For G⁻¹ = R and P = RMᵀ, accumulate row sums of
    // |P| C E + S (|M| + E) and the preconditioned residual bound
    // |P| C w + S (|e| + w). For weight radii F, the perturbation
    // of RAᵀW is bounded by S = |P| F + |R| Eᵀ (C + F).
    fn bounds(rows: &[Row], inverse: &[Vec<Q>], y: &[Q]) -> Result<Bounds, VerificationError> {
        let n = y.len();
        let abs_inverse: Vec<Vec<Q>> = inverse
            .iter()
            .map(|column| column.iter().map(absolute).collect())
            .collect();
        let mut growth = Vec::new();
        growth
            .try_reserve_exact(n)
            .map_err(|_| VerificationError::Limit)?;
        growth.resize(n, Q::ZERO);
        let mut forcing = Vec::new();
        forcing
            .try_reserve_exact(n)
            .map_err(|_| VerificationError::Limit)?;
        forcing.resize(n, Q::ZERO);
        let mut distances = Vec::new();
        distances
            .try_reserve_exact(rows.len())
            .map_err(|_| VerificationError::Limit)?;
        let mut loss_upper = Q::ZERO;

        for row in rows {
            let p = apply(inverse, &row.mid);
            let s = apply(&abs_inverse, &row.radii);
            let mut radius_sum = Q::ZERO;
            let mut magnitude_sum = Q::ZERO;
            let mut residual = row.response.clone();
            let mut w = row.noise.clone();
            for ((a, r), x) in row.mid.iter().zip(&row.radii).zip(y) {
                radius_sum += r;
                magnitude_sum += absolute(a) + r;
                residual -= a * x;
                w += r * absolute(x);
            }
            let e = absolute(&residual);
            let u = &e + &w;
            for (j, s) in s.into_iter().enumerate() {
                let a = absolute(&p[j]);
                let (a, s) = if let Some(weight) = &row.weight {
                    (&a * &weight.mid, &a * &weight.radius + s * &weight.upper)
                } else {
                    (a, s)
                };
                growth[j] += &a * &radius_sum + &s * &magnitude_sum;
                forcing[j] += &a * &w + &s * &u;
            }
            // Evaluating at the feasible midpoint fit y bounds the
            // optimum from above. Its residual may be nonzero.
            let mut term = &u * &u;
            if let Some(weight) = &row.weight {
                term *= &weight.upper;
            }
            loss_upper += term;
            distances.push(e - w);
        }
        Ok(Bounds {
            growth,
            forcing,
            distances,
            loss_upper,
        })
    }

    fn outward(lo: &Q, hi: &Q, cx: &mut Context) -> Result<Entry, VerificationError> {
        let lower = Entry::from_rational(lo, cx)?.into_bounds().0;
        let upper = Entry::from_rational(hi, cx)?.into_bounds().1;
        Ok(Entry::new(lower, upper)?)
    }

    fn loss(
        rows: &[Row],
        radii: &[Q],
        b: Bounds,
        cx: &mut Context,
    ) -> Result<Entry, VerificationError> {
        if rows.len() == radii.len() {
            // A certified square design is invertible for every choice.
            return Ok(Entry::singleton(Decimal::ZERO)?);
        }
        let mut lower = Q::ZERO;
        for (row, mut distance) in rows.iter().zip(b.distances) {
            // |b − Ax| ≥ max(0, |e| − w − (|M|+E) rad(x)).
            for ((a, r), delta) in row.mid.iter().zip(&row.radii).zip(radii) {
                distance -= (absolute(a) + r) * delta;
            }
            if distance > Q::ZERO {
                let mut term = &distance * &distance;
                if let Some(weight) = &row.weight {
                    term *= &weight.lower;
                }
                lower += term;
            }
        }
        outward(&lower, &b.loss_upper, cx)
    }

    fn input<'a>(
        (m, n): (usize, usize),
        matrix: &impl Index<(usize, usize), Output = Entry>,
        rhs: impl ExactSizeIterator<Item = &'a Entry>,
        precision: usize,
    ) -> Result<(Vec<Row>, Context), VerificationError> {
        let cx = checked_context((m, m), Some(rhs.len()), precision)?;
        let mut rows = Vec::new();
        rows.try_reserve_exact(m)
            .map_err(|_| VerificationError::Limit)?;
        for (i, b) in rhs.enumerate() {
            let (response, noise) = split(b)?;
            let mut mid = Vec::new();
            mid.try_reserve_exact(n)
                .map_err(|_| VerificationError::Limit)?;
            let mut radii = Vec::new();
            radii
                .try_reserve_exact(n)
                .map_err(|_| VerificationError::Limit)?;
            for j in 0..n {
                let (a, r) = split(&matrix[(i, j)])?;
                mid.push(a);
                radii.push(r);
            }
            rows.push(Row {
                mid,
                radii,
                response,
                noise,
                weight: None,
            });
        }
        Ok((rows, cx))
    }

    pub(super) fn verify<'a, V>(
        shape: (usize, usize),
        matrix: &impl Index<(usize, usize), Output = Entry>,
        rhs: impl ExactSizeIterator<Item = &'a Entry>,
        precision: usize,
        output: impl FnOnce(Vec<Entry>) -> V,
    ) -> Result<Verification<LeastSquaresEnclosure<V>>, VerificationError> {
        let (rows, cx) = input(shape, matrix, rhs, precision)?;
        fit(&rows, shape.1, cx, output)
    }

    pub(super) fn weighted<'a, 'b, V>(
        shape: (usize, usize),
        matrix: &impl Index<(usize, usize), Output = Entry>,
        rhs: impl ExactSizeIterator<Item = &'a Entry>,
        weights: impl ExactSizeIterator<Item = &'b Entry>,
        precision: usize,
        output: impl FnOnce(Vec<Entry>) -> V,
    ) -> Result<Verification<LeastSquaresEnclosure<V>>, WeightedLeastSquaresError> {
        let responses = rhs.len();
        if shape.0 != responses || shape.0 != weights.len() {
            return Err(WeightedLeastSquaresError::Length {
                rows: shape.0,
                responses,
                weights: weights.len(),
            });
        }
        let (mut rows, cx) = input(shape, matrix, rhs, precision)?;
        for (i, (row, w)) in rows.iter_mut().zip(weights).enumerate() {
            let (mid, radius) = split(w)?;
            if mid < radius {
                return Err(WeightedLeastSquaresError::NegativeWeight { row: i });
            }
            row.weight = Some(Weight {
                lower: &mid - &radius,
                upper: &mid + &radius,
                mid,
                radius,
            });
        }
        // Drop only identically zero weights. If an interval touches
        // zero, its entire uncertainty still enters the contraction test.
        rows.retain(|row| row.weight.as_ref().is_none_or(|w| w.upper != Q::ZERO));
        Ok(fit(&rows, shape.1, cx, output)?)
    }

    fn fit<V>(
        rows: &[Row],
        n: usize,
        mut cx: Context,
        output: impl FnOnce(Vec<Entry>) -> V,
    ) -> Result<Verification<LeastSquaresEnclosure<V>>, VerificationError> {
        let (gram, v) = normal_equations(rows, n)?;
        let inverse = match elimination::inverse(&gram, n) {
            Ok(inverse) => inverse,
            Err(SolveError::Singular { column }) => {
                return Ok(Verification::SingularMidpoint { column });
            }
            Err(e) => return Err(VerificationError::System(e)),
        };
        let y = apply(&inverse, &v);
        let b = bounds(rows, &inverse, &y)?;
        let defect = max(&b.growth);
        if defect >= Q::ONE {
            return Ok(Verification::Unresolved { defect });
        }
        let radius = max(&b.forcing).checked_div(&(Q::ONE - &defect))?;
        let mut coefficients = Vec::new();
        coefficients
            .try_reserve_exact(n)
            .map_err(|_| VerificationError::Limit)?;
        let mut radii = Vec::new();
        radii
            .try_reserve_exact(n)
            .map_err(|_| VerificationError::Limit)?;
        for ((x, h), q) in y.iter().zip(&b.forcing).zip(&b.growth) {
            let r = h + q * &radius;
            coefficients.push(outward(&(x - &r), &(x + &r), &mut cx)?);
            radii.push(r);
        }
        let residual_sum_squares = loss(rows, &radii, b, &mut cx)?;
        Ok(Verification::Certified {
            bounds: LeastSquaresEnclosure {
                coefficients: output(coefficients),
                residual_sum_squares,
            },
            defect,
            radius,
        })
    }
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, ArrayBase, Data, Ix1, Ix2};

    use super::{
        Decimal, Interval, LeastSquaresEnclosure, Verification, VerificationError,
        VerifiedLeastSquares, VerifiedWeightedLeastSquares, WeightedLeastSquaresError, normal,
    };
    type Entry = Interval<Decimal>;
    impl<S: Data<Elem = Entry>, B: Data<Elem = Entry>> VerifiedLeastSquares<ArrayBase<B, Ix1>>
        for ArrayBase<S, Ix2>
    {
        type Coefficients = Array1<Entry>;
        fn verified_least_squares(
            &self,
            rhs: &ArrayBase<B, Ix1>,
            precision: usize,
        ) -> Result<Verification<LeastSquaresEnclosure<Self::Coefficients>>, VerificationError>
        {
            normal::verify(self.dim(), self, rhs.iter(), precision, Array1::from_vec)
        }
    }

    impl<S: Data<Elem = Entry>, B: Data<Elem = Entry>>
        VerifiedWeightedLeastSquares<ArrayBase<B, Ix1>> for ArrayBase<S, Ix2>
    {
        fn verified_weighted_least_squares<'a>(
            &self,
            rhs: &ArrayBase<B, Ix1>,
            weights: impl IntoIterator<Item = &'a Entry, IntoIter: ExactSizeIterator>,
            precision: usize,
        ) -> Result<
            Verification<LeastSquaresEnclosure<Self::Coefficients>>,
            WeightedLeastSquaresError,
        > {
            normal::weighted(
                self.dim(),
                self,
                rhs.iter(),
                weights.into_iter(),
                precision,
                Array1::from_vec,
            )
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DVector, Dim, Matrix, Storage, U1, Vector};

    use super::{
        Decimal, Interval, LeastSquaresEnclosure, Verification, VerificationError,
        VerifiedLeastSquares, VerifiedWeightedLeastSquares, WeightedLeastSquaresError, normal,
    };
    type Entry = Interval<Decimal>;
    impl<R: Dim, C: Dim, S: Storage<Entry, R, C>, N: Dim, B: Storage<Entry, N, U1>>
        VerifiedLeastSquares<Vector<Entry, N, B>> for Matrix<Entry, R, C, S>
    {
        type Coefficients = DVector<Entry>;
        fn verified_least_squares(
            &self,
            rhs: &Vector<Entry, N, B>,
            precision: usize,
        ) -> Result<Verification<LeastSquaresEnclosure<Self::Coefficients>>, VerificationError>
        {
            normal::verify(self.shape(), self, rhs.iter(), precision, DVector::from_vec)
        }
    }

    impl<R: Dim, C: Dim, S: Storage<Entry, R, C>, N: Dim, B: Storage<Entry, N, U1>>
        VerifiedWeightedLeastSquares<Vector<Entry, N, B>> for Matrix<Entry, R, C, S>
    {
        fn verified_weighted_least_squares<'a>(
            &self,
            rhs: &Vector<Entry, N, B>,
            weights: impl IntoIterator<Item = &'a Entry, IntoIter: ExactSizeIterator>,
            precision: usize,
        ) -> Result<
            Verification<LeastSquaresEnclosure<Self::Coefficients>>,
            WeightedLeastSquaresError,
        > {
            normal::weighted(
                self.shape(),
                self,
                rhs.iter(),
                weights.into_iter(),
                precision,
                DVector::from_vec,
            )
        }
    }
}
