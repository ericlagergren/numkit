//! Uniform bounds for real least-squares coefficients and optimal loss.
use numkit::{Decimal, Interval};

use super::{Verification, VerificationError};

/// Enclosures of all optimal fits to the supplied design and response.
#[derive(Debug, Clone, PartialEq)]
pub struct LeastSquaresEnclosure<V> {
    /// Coefficients in input column order, with no implicit intercept.
    pub coefficients: V,
    /// Enclosure of the minimum sum of squared residuals for each
    /// admissible pair of design matrix and response vector.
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
    /// Rejects response length mismatches, more than 32 rows or 16
    /// columns, and precision outside 1..=4096. Nonzero endpoints require
    /// at most 1,024 coefficient digits, adjusted exponent below 1,024 and
    /// scale at most 1,024. Arithmetic and workspace errors propagate.
    fn verified_least_squares(
        &self,
        rhs: &Rhs,
        precision: usize,
    ) -> Result<Verification<LeastSquaresEnclosure<Self::Coefficients>>, VerificationError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod normal {
    use core::ops::Index;

    use numkit::{Context, Rational as Q};

    use super::{Decimal, Interval, LeastSquaresEnclosure, Verification, VerificationError};
    use crate::solve::{
        SolveError, elimination,
        verified::kernel::{absolute, apply, checked_context, max, split},
    };

    type Entry = Interval<Decimal>;

    struct Row {
        mid: Vec<Q>,
        radii: Vec<Q>,
        response: Q,
        noise: Q,
    }

    // G = MᵀM and v = Mᵀd, with M and d the exact input midpoints.
    fn normal_equations(rows: &[Row], n: usize) -> (Vec<Q>, Vec<Q>) {
        let mut gram = vec![Q::ZERO; n * n];
        let mut v = vec![Q::ZERO; n];
        for row in rows {
            for (i, a) in row.mid.iter().enumerate() {
                v[i] += a * &row.response;
                for (j, b) in row.mid.iter().enumerate() {
                    gram[i * n + j] += a * b;
                }
            }
        }
        (gram, v)
    }

    struct Bounds {
        growth: Vec<Q>,
        forcing: Vec<Q>,
        distances: Vec<Q>,
        loss_upper: Q,
    }

    // For G⁻¹ = R and P = RMᵀ accumulate row sums of
    // |P| E + |R| Eᵀ (|M| + E) and the preconditioned residual bound
    // |P| w + |R| Eᵀ (|e| + w). Compute one column at a time.
    fn bounds(rows: &[Row], inverse: &[Vec<Q>], y: &[Q]) -> Bounds {
        let n = y.len();
        let abs_inverse: Vec<Vec<Q>> = inverse
            .iter()
            .map(|column| column.iter().map(absolute).collect())
            .collect();
        let mut growth = vec![Q::ZERO; n];
        let mut forcing = vec![Q::ZERO; n];
        let mut distances = Vec::with_capacity(rows.len());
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
            for j in 0..n {
                let a = absolute(&p[j]);
                growth[j] += &a * &radius_sum + &s[j] * &magnitude_sum;
                forcing[j] += &a * &w + &s[j] * &u;
            }
            // Evaluating at the feasible midpoint fit y bounds the
            // optimum from above. Its residual may be nonzero.
            loss_upper += &u * &u;
            distances.push(e - w);
        }
        Bounds {
            growth,
            forcing,
            distances,
            loss_upper,
        }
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
                lower += &distance * &distance;
            }
        }
        outward(&lower, &b.loss_upper, cx)
    }

    pub(super) fn verify<'a, V>(
        (m, n): (usize, usize),
        matrix: &impl Index<(usize, usize), Output = Entry>,
        rhs: impl ExactSizeIterator<Item = &'a Entry>,
        precision: usize,
        output: impl FnOnce(Vec<Entry>) -> V,
    ) -> Result<Verification<LeastSquaresEnclosure<V>>, VerificationError> {
        // Apply the solve kernel's row, response and precision limits.
        let mut cx = checked_context((m, m), Some(rhs.len()), precision)?;
        if n > 16 {
            return Err(VerificationError::Limit);
        }
        let mut rows = Vec::with_capacity(m);
        for (i, b) in rhs.enumerate() {
            let (response, noise) = split(b)?;
            let mut mid = Vec::with_capacity(n);
            let mut radii = Vec::with_capacity(n);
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
            });
        }
        let (gram, v) = normal_equations(&rows, n);
        let inverse = match elimination::inverse(&gram, n) {
            Ok(inverse) => inverse,
            Err(SolveError::Singular { column }) => {
                return Ok(Verification::SingularMidpoint { column });
            }
            Err(e) => return Err(VerificationError::System(e)),
        };
        let y = apply(&inverse, &v);
        let b = bounds(&rows, &inverse, &y);
        let defect = max(&b.growth);
        if defect >= Q::ONE {
            return Ok(Verification::Unresolved { defect });
        }
        let radius = max(&b.forcing).checked_div(&(Q::ONE - &defect))?;
        let mut coefficients = Vec::with_capacity(n);
        let mut radii = Vec::with_capacity(n);
        for ((x, h), q) in y.iter().zip(&b.forcing).zip(&b.growth) {
            let r = h + q * &radius;
            coefficients.push(outward(&(x - &r), &(x + &r), &mut cx)?);
            radii.push(r);
        }
        let residual_sum_squares = loss(&rows, &radii, b, &mut cx)?;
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
        VerifiedLeastSquares, normal,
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
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DVector, Dim, Matrix, Storage, U1, Vector};

    use super::{
        Decimal, Interval, LeastSquaresEnclosure, Verification, VerificationError,
        VerifiedLeastSquares, normal,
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
}
