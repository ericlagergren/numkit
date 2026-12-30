//! A posteriori verification using a caller's preconditioner and approximation.
use core::fmt;

use numkit::Rational;

use super::VerificationError;

mod box_test;
pub use box_test::{
    CorrectionBox, CorrectionBoxError, VerifiedComplexCorrectionBox, VerifiedCorrectionBox,
};

/// Bounds for the map T(x) = x + R(b − Ax) at a supplied point y.
///
/// Write A = M ± Δ and b = c ± δ with exact midpoints and radii.
/// Absolute values are entrywise. For complex systems use interleaved
/// real coordinates in logical order, real part then imaginary part.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CorrectionEvidence {
    /// B = |I − RM| + |R|Δ bounds |I − RA| for every admissible A.
    pub comparison: Vec<Vec<Rational>>,
    /// Bound z on |T(y) − y|. Real systems use
    /// z = |R(c − My)| + |R|(δ + Δ|y|). Complex systems combine the
    /// coefficients of each uncertain entry before taking absolute values.
    pub residual: Vec<Rational>,
}

fn row_sum(row: &[Rational]) -> Rational {
    row.iter().fold(Rational::ZERO, |sum, x| sum + x)
}

impl CorrectionEvidence {
    /// Maximum row sum q of the comparison matrix. The test requires q < 1.
    pub fn defect(&self) -> Rational {
        self.comparison
            .iter()
            .map(|r| row_sum(r))
            .max()
            .unwrap_or(Rational::ZERO)
    }

    /// Upper bound on the infinity norm of R(b − Ay).
    pub fn residual_norm(&self) -> Rational {
        self.residual
            .iter()
            .max()
            .cloned()
            .unwrap_or(Rational::ZERO)
    }
}

/// Result of checking a supplied approximation against a whole family.
#[derive(Debug, Clone, PartialEq)]
pub enum CorrectionVerification<V> {
    /// Every admissible system has a unique solution.
    Certified {
        /// Outward-rounded enclosures of yᵢ ± (zᵢ + ρ Σⱼ Bᵢⱼ).
        bounds: V,
        /// Uniform infinity-norm bound ρ = max(z)/(1−q) before rounding.
        /// For complex systems this bounds each real coordinate separately.
        radius: Rational,
        /// Exact bounds on the iteration matrix and preconditioned residual.
        evidence: CorrectionEvidence,
    },
    /// q ≥ 1. The test leaves invertibility and the error undecided.
    Unresolved {
        /// Exact bounds, including the residual even if the test failed.
        evidence: CorrectionEvidence,
    },
}

/// Malformed point data or an underlying interval verification error.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CorrectionError {
    /// The point preconditioner must have the same shape as the matrix.
    Preconditioner {
        /// Required square order.
        order: usize,
        /// Actual preconditioner shape.
        actual: (usize, usize),
    },
    /// The point approximation must have one entry per column.
    Approximation {
        /// Required vector length.
        expected: usize,
        /// Supplied vector length.
        actual: usize,
    },
    /// Invalid interval system, unsupported work size or arithmetic failure.
    Verification(VerificationError),
}

impl From<VerificationError> for CorrectionError {
    fn from(error: VerificationError) -> Self {
        Self::Verification(error)
    }
}

impl fmt::Display for CorrectionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Preconditioner { order, actual } => write!(
                f,
                "expected a {order}×{order} preconditioner, got {}×{}",
                actual.0, actual.1
            ),
            Self::Approximation { expected, actual } => {
                write!(f, "expected {expected} approximation entries, got {actual}")
            }
            Self::Verification(e) => e.fmt(f),
        }
    }
}

impl core::error::Error for CorrectionError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Verification(e) => Some(e),
            _ => None,
        }
    }
}

/// Verify an approximate solution y with a point preconditioner R.
pub trait VerifiedCorrection<Rhs, Preconditioner, Approximation> {
    /// Owned vector of solution intervals in the input array library.
    type Output;

    /// Certify Ax = b for independent `Interval<Decimal>` entries of A
    /// and b. Supply R as a square `Decimal` matrix and y as a `Decimal`
    /// vector. Neither a factorization nor a prior proof of invertibility
    /// is required. The exact [`CorrectionEvidence`] tests contraction
    /// of x ↦ x + R(b − Ax). Only q < 1 certifies every solution.
    /// An empty system has zero defect and radius.
    ///
    /// # Errors
    ///
    /// A and R must be square with the same order. Vectors must have
    /// that length. Precision must be in `1..=Context::MAX_PRECISION`.
    /// All point values must be finite. Arithmetic errors propagate.
    fn verified_correction(
        &self,
        rhs: &Rhs,
        preconditioner: &Preconditioner,
        approximation: &Approximation,
        precision: usize,
    ) -> Result<CorrectionVerification<Self::Output>, CorrectionError>;
}

/// Verify an approximation and preconditioner for complex rectangular data.
pub trait VerifiedComplexCorrection<Rhs, Preconditioner, Approximation> {
    /// Owned vector of complex solution rectangles.
    type Output;

    /// Check Ax = b for independent `Complex<Interval<Decimal>>`
    /// entries of A and b using point `Complex<Decimal>` entries of R
    /// and y. The test uses the real infinity norm after interleaving
    /// each real part with its imaginary part. The radius bounds each
    /// coordinate separately. The modulus of a complex error can exceed it.
    ///
    /// Compute the coefficient Rᵢₖ yⱼ of each uncertain Aₖⱼ before
    /// bounding its contribution to the residual. This preserves
    /// cancellations between the two occurrences of each real coordinate.
    /// See [`CorrectionEvidence`] for the exact comparison and residual.
    ///
    /// # Errors
    ///
    /// Shape, precision and finite input requirements match
    /// [`VerifiedCorrection::verified_correction`].
    fn verified_complex_correction(
        &self,
        rhs: &Rhs,
        preconditioner: &Preconditioner,
        approximation: &Approximation,
        precision: usize,
    ) -> Result<CorrectionVerification<Self::Output>, CorrectionError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod complex;

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod kernel {
    use core::ops::Index;

    use numkit::{Context, ConversionError, Decimal, Interval, Rational as Q};

    use super::{
        super::kernel::{absolute, checked_context, exact, split},
        CorrectionError, CorrectionEvidence, CorrectionVerification, VerificationError, row_sum,
    };

    type Bounds = Interval<Decimal>;
    type Pair = (Q, Q);

    pub(super) fn point(x: &Decimal) -> Result<Q, VerificationError> {
        if !x.is_finite() {
            return Err(ConversionError::NonFinite.into());
        }
        exact(x)
    }

    fn measure(
        matrix: &[Vec<Pair>],
        residual: &[Pair],
        r: &impl Index<(usize, usize), Output = Decimal>,
    ) -> Result<CorrectionEvidence, VerificationError> {
        let n = matrix.len();
        n.checked_mul(n).ok_or(VerificationError::Limit)?;
        let mut comparison = Vec::new();
        comparison
            .try_reserve_exact(n)
            .map_err(|_| VerificationError::Limit)?;
        let mut z = Vec::new();
        z.try_reserve_exact(n)
            .map_err(|_| VerificationError::Limit)?;
        for i in 0..n {
            // Keep signed midpoint products until after summation to
            // preserve cancellation in I−RM and R(c−My).
            let mut row = Vec::new();
            row.try_reserve_exact(n)
                .map_err(|_| VerificationError::Limit)?;
            row.resize(n, Q::ZERO);
            let mut uncertainty = Vec::new();
            uncertainty
                .try_reserve_exact(n)
                .map_err(|_| VerificationError::Limit)?;
            uncertainty.resize(n, Q::ZERO);
            row[i] = Q::ONE;
            let (mut center, mut radius) = (Q::ZERO, Q::ZERO);
            for (k, entries) in matrix.iter().enumerate() {
                let value = point(&r[(i, k)])?;
                if value == Q::ZERO {
                    continue;
                }
                let weight = absolute(&value);
                for (j, (m, d)) in entries.iter().enumerate() {
                    row[j] -= &value * m;
                    uncertainty[j] += &weight * d;
                }
                center += &value * &residual[k].0;
                radius += &weight * &residual[k].1;
            }
            for (x, delta) in row.iter_mut().zip(uncertainty) {
                *x = absolute(x) + delta;
            }
            comparison.push(row);
            z.push(absolute(&center) + radius);
        }
        Ok(CorrectionEvidence {
            comparison,
            residual: z,
        })
    }

    pub(super) fn context(
        shapes: ((usize, usize), (usize, usize)),
        rhs_len: usize,
        approximation_len: usize,
        precision: usize,
    ) -> Result<Context, CorrectionError> {
        let (shape, actual) = shapes;
        let cx = checked_context(shape, Some(rhs_len), precision)?;
        let n = shape.0;
        if actual != shape {
            return Err(CorrectionError::Preconditioner { order: n, actual });
        }
        if approximation_len != n {
            return Err(CorrectionError::Approximation {
                expected: n,
                actual: approximation_len,
            });
        }
        Ok(cx)
    }

    pub(super) struct Prepared {
        pub(super) cx: Context,
        pub(super) y: Vec<Q>,
        pub(super) evidence: CorrectionEvidence,
    }

    pub(super) fn prepare<'a>(
        shapes: ((usize, usize), (usize, usize)),
        matrix: &impl Index<(usize, usize), Output = Bounds>,
        rhs: impl ExactSizeIterator<Item = &'a Bounds>,
        r: &impl Index<(usize, usize), Output = Decimal>,
        y: impl ExactSizeIterator<Item = &'a Decimal>,
        precision: usize,
    ) -> Result<Prepared, CorrectionError> {
        let cx = context(shapes, rhs.len(), y.len(), precision)?;
        let n = rhs.len();
        n.checked_mul(n).ok_or(VerificationError::Limit)?;
        let y = y.map(point).collect::<Result<Vec<_>, _>>()?;
        let magnitude: Vec<_> = y.iter().map(absolute).collect();
        let mut rows = Vec::new();
        rows.try_reserve_exact(n)
            .map_err(|_| VerificationError::Limit)?;
        let mut residual = Vec::new();
        residual
            .try_reserve_exact(n)
            .map_err(|_| VerificationError::Limit)?;
        for (i, b) in rhs.enumerate() {
            let (mut center, mut radius) = split(b)?;
            let mut row = Vec::new();
            row.try_reserve_exact(n)
                .map_err(|_| VerificationError::Limit)?;
            for (j, x) in y.iter().enumerate() {
                let (m, d) = split(&matrix[(i, j)])?;
                center -= &m * x;
                radius += &d * &magnitude[j];
                row.push((m, d));
            }
            rows.push(row);
            residual.push((center, radius));
        }
        let evidence = measure(&rows, &residual, r)?;
        Ok(Prepared { cx, y, evidence })
    }

    pub(super) fn pack(data: Vec<Bounds>) -> Vec<Bounds> {
        data
    }

    pub(super) fn bounds(
        mut cx: Context,
        y: &[Q],
        radii: impl Iterator<Item = Q>,
    ) -> Result<Vec<Bounds>, VerificationError> {
        let mut bounds = Vec::with_capacity(y.len());
        for (x, delta) in y.iter().zip(radii) {
            let lo = Bounds::from_rational(&(x - &delta), &mut cx)?
                .into_bounds()
                .0;
            let hi = Bounds::from_rational(&(x + &delta), &mut cx)?
                .into_bounds()
                .1;
            bounds.push(Bounds::new(lo, hi)?);
        }
        Ok(bounds)
    }

    pub(super) fn uniform<V>(
        system: Prepared,
        output: impl FnOnce(Vec<Bounds>) -> V,
    ) -> Result<CorrectionVerification<V>, CorrectionError> {
        let Prepared { cx, y, evidence } = system;
        let q = evidence.defect();
        if q >= Q::ONE {
            return Ok(CorrectionVerification::Unresolved { evidence });
        }
        let radius = evidence
            .residual_norm()
            .checked_div(&(Q::ONE - q))
            .map_err(VerificationError::from)?;
        let radii = evidence
            .comparison
            .iter()
            .zip(&evidence.residual)
            .map(|(row, z)| z + row_sum(row) * &radius);
        let bounds = bounds(cx, &y, radii)?;
        Ok(CorrectionVerification::Certified {
            bounds: output(bounds),
            radius,
            evidence,
        })
    }
}

// Each adapter supplies the shape and owned vector constructor. Both
// inclusion tests use exactly the same preparation for a given domain.
#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
macro_rules! corrections {
    () => {
        adapter!(
            VerifiedCorrection,
            verified_correction,
            Bounds,
            Decimal,
            kernel,
            kernel::uniform,
            CorrectionVerification,
            CorrectionError
        );
        adapter!(
            VerifiedComplexCorrection,
            verified_complex_correction,
            Complex<Bounds>,
            Complex<Decimal>,
            complex,
            kernel::uniform,
            CorrectionVerification,
            CorrectionError
        );
        adapter!(
            VerifiedCorrectionBox,
            verified_correction_box,
            Bounds,
            Decimal,
            kernel,
            box_test::check,
            CorrectionBox,
            CorrectionBoxError,
            radii
        );
        adapter!(
            VerifiedComplexCorrectionBox,
            verified_complex_correction_box,
            Complex<Bounds>,
            Complex<Decimal>,
            complex,
            box_test::check,
            CorrectionBox,
            CorrectionBoxError,
            radii
        );
    };
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, ArrayBase, Data, Ix1, Ix2};
    use numkit::{Complex, Decimal, Interval};

    use super::{
        CorrectionBox, CorrectionBoxError, CorrectionError, CorrectionVerification,
        VerifiedComplexCorrection, VerifiedComplexCorrectionBox, VerifiedCorrection,
        VerifiedCorrectionBox, box_test, complex, kernel,
    };
    type Bounds = Interval<Decimal>;

    macro_rules! adapter {
        ($name:ident, $method:ident, $box:ty, $point:ty, $module:ident,
            $check:path, $result:ident, $error:ident $(,$radii:ident)?) => {
            impl<
                A: Data<Elem = $box>,
                B: Data<Elem = $box>,
                R: Data<Elem = $point>,
                Y: Data<Elem = $point>,
            > $name<ArrayBase<B, Ix1>, ArrayBase<R, Ix2>, ArrayBase<Y, Ix1>> for ArrayBase<A, Ix2>
            {
                type Output = Array1<$box>;
                fn $method(
                    &self,
                    rhs: &ArrayBase<B, Ix1>,
                    r: &ArrayBase<R, Ix2>,
                    y: &ArrayBase<Y, Ix1>,
                    $($radii: &[Decimal],)?
                    precision: usize,
                ) -> Result<$result<Self::Output>, $error> {
                    let prepared = $module::prepare(
                        (self.dim(), r.dim()),
                        self,
                        rhs.iter(),
                        r,
                        y.iter(),
                        precision,
                    )?;
                    $check(prepared, $($radii,)? |data| Array1::from_vec($module::pack(data)))
                }
            }
        };
    }

    corrections!();
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DVector, Dim, Matrix, Storage, U1, Vector};
    use numkit::{Complex, Decimal, Interval};

    use super::{
        CorrectionBox, CorrectionBoxError, CorrectionError, CorrectionVerification,
        VerifiedComplexCorrection, VerifiedComplexCorrectionBox, VerifiedCorrection,
        VerifiedCorrectionBox, box_test, complex, kernel,
    };
    type Bounds = Interval<Decimal>;

    macro_rules! adapter {
        ($name:ident, $method:ident, $box:ty, $point:ty, $module:ident,
            $check:path, $result:ident, $error:ident $(,$radii:ident)?) => {
            impl<
                M: Dim,
                N: Dim,
                A: Storage<$box, M, N>,
                L: Dim,
                B: Storage<$box, L, U1>,
                P: Dim,
                Q: Dim,
                R: Storage<$point, P, Q>,
                K: Dim,
                Y: Storage<$point, K, U1>,
            > $name<Vector<$box, L, B>, Matrix<$point, P, Q, R>, Vector<$point, K, Y>>
                for Matrix<$box, M, N, A>
            {
                type Output = DVector<$box>;
                fn $method(
                    &self,
                    rhs: &Vector<$box, L, B>,
                    r: &Matrix<$point, P, Q, R>,
                    y: &Vector<$point, K, Y>,
                    $($radii: &[Decimal],)?
                    precision: usize,
                ) -> Result<$result<Self::Output>, $error> {
                    let prepared = $module::prepare(
                        (self.shape(), r.shape()),
                        self,
                        rhs.iter(),
                        r,
                        y.iter(),
                        precision,
                    )?;
                    $check(prepared, $($radii,)? |data| DVector::from_vec($module::pack(data)))
                }
            }
        };
    }

    corrections!();
}
