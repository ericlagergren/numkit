//! Certified eigenvalue counts for real and complex interval matrices.

use core::fmt;

use numkit::{Complex, Decimal, Rational as Q};

use crate::VerificationError;

/// A closed diagonal rectangle plus a centered closed Euclidean disk.
/// A real diagonal interval has imaginary bounds zero.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GershgorinRegion {
    diagonal_lo: Complex<Q>,
    diagonal_hi: Complex<Q>,
    radius: Q,
}

impl GershgorinRegion {
    /// Lower-left corner of the diagonal rectangle.
    pub const fn diagonal_lo(&self) -> &Complex<Q> {
        &self.diagonal_lo
    }

    /// Upper-right corner of the diagonal rectangle.
    pub const fn diagonal_hi(&self) -> &Complex<Q> {
        &self.diagonal_hi
    }

    /// Sum of the off-diagonal modulus bounds in this row, including
    /// any weight ratios used in the similarity transformation.
    pub const fn radius(&self) -> &Q {
        &self.radius
    }

    fn distance_squared(&self, lo: &Complex<Q>, hi: &Complex<Q>) -> Q {
        let gap = |a: &Q, b: &Q, c: &Q, d: &Q| {
            if b < c {
                c - b
            } else if d < a {
                a - d
            } else {
                Q::ZERO
            }
        };
        let dx = gap(&self.diagonal_lo.re, &self.diagonal_hi.re, &lo.re, &hi.re);
        let dy = gap(&self.diagonal_lo.im, &self.diagonal_hi.im, &lo.im, &hi.im);
        &dx * &dx + &dy * &dy
    }

    /// Test a rational complex point, including exact boundary contact.
    pub fn contains(&self, point: &Complex<Q>) -> bool {
        self.distance_squared(point, point) <= &self.radius * &self.radius
    }

    /// Test closed intersection using exact squared rectangle distances.
    pub fn intersects(&self, other: &Self) -> bool {
        let sum = &self.radius + &other.radius;
        self.distance_squared(&other.diagonal_lo, &other.diagonal_hi) <= &sum * &sum
    }
}

/// A cover of the spectrum of every admissible matrix, with certified
/// counts of eigenvalues including algebraic multiplicity.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GershgorinCover {
    regions: Vec<GershgorinRegion>,
    components: Vec<Vec<usize>>,
}

impl GershgorinCover {
    /// One region per logical matrix row in input order.
    pub fn regions(&self) -> &[GershgorinRegion] {
        &self.regions
    }

    /// Connected groups of overlapping regions. Each group lists the
    /// zero-based row indices in increasing order. Groups are ordered
    /// by first row. The union for each group contains exactly as many
    /// eigenvalues as there are indices in that group.
    pub fn components(&self) -> &[Vec<usize>] {
        &self.components
    }

    /// Excluding zero proves nonsingularity of the entire family.
    /// Containment leaves this question undecided.
    pub fn excludes_zero(&self) -> bool {
        let zero = Complex::new(Q::ZERO, Q::ZERO);
        self.regions.iter().all(|r| !r.contains(&zero))
    }
}

/// Verified Gershgorin regions for independent real or complex
/// interval entries, without a symmetry requirement.
pub trait VerifiedGershgorin {
    /// Enclose all eigenvalues of a square matrix of `Interval<Decimal>`
    /// or `Complex<Interval<Decimal>>` entries. Sum off-diagonal
    /// magnitudes as rationals, rounding each non-axis-aligned complex
    /// magnitude upward to `precision` significant decimal digits.
    /// Touching regions form part of the same connected component.
    /// Empty matrices give an empty cover.
    ///
    /// # Errors
    ///
    /// Rejects nonsquare matrices and precision outside
    /// `1..=Context::MAX_PRECISION`. Arithmetic errors
    /// propagate.
    fn verified_gershgorin(&self, precision: usize) -> Result<GershgorinCover, VerificationError>;
}

/// Invalid diagonal scaling or a failure of the underlying verification.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum WeightedGershgorinError {
    /// The number of weights differs from the matrix order.
    Length {
        /// Number of rows.
        expected: usize,
        /// Number of supplied weights.
        actual: usize,
    },
    /// First nonfinite or nonpositive weight, in zero-based row order.
    InvalidWeight(usize),
    /// Matrix shape, numeric limits or arithmetic prevented verification.
    Verification(VerificationError),
}

impl fmt::Display for WeightedGershgorinError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Length { expected, actual } => {
                write!(f, "expected {expected} weights, got {actual}")
            }
            Self::InvalidWeight(i) => write!(f, "weight {i} must be finite and positive"),
            Self::Verification(e) => e.fmt(f),
        }
    }
}

impl core::error::Error for WeightedGershgorinError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Verification(e) => Some(e),
            _ => None,
        }
    }
}

impl From<VerificationError> for WeightedGershgorinError {
    fn from(error: VerificationError) -> Self {
        Self::Verification(error)
    }
}

/// Verified eigenvalue counts after a positive diagonal similarity.
pub trait VerifiedWeightedGershgorin: VerifiedGershgorin {
    /// For D = diag(weights), enclose the spectrum of D⁻¹ A D, which
    /// equals that of A with multiplicities. The diagonal rectangles
    /// stay fixed. Multiply each off-diagonal bound in row i, column j
    /// by wⱼ/wᵢ after bounding its magnitude as in [`VerifiedGershgorin`].
    /// Scaling and summation are exact. Multiplying all weights by the
    /// same positive factor leaves the cover unchanged.
    ///
    /// Different rows can widen or narrow. Component tests are exact
    /// for the returned regions, which can overestimate the spectrum.
    ///
    /// # Errors
    ///
    /// Requires one positive finite weight per logical row. Weights
    /// follow the same limits as nonzero endpoints in
    /// [`VerifiedGershgorin::verified_gershgorin`]. The same matrix,
    /// precision and arithmetic errors propagate.
    fn verified_weighted_gershgorin(
        &self,
        weights: &[Decimal],
        precision: usize,
    ) -> Result<GershgorinCover, WeightedGershgorinError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod kernel {
    use core::ops::Index;

    use numkit::{Complex, Context, ConversionError, Decimal, Interval, Rounding};

    use super::{
        GershgorinCover, GershgorinRegion, Q, VerificationError, VerifiedGershgorin,
        VerifiedWeightedGershgorin, WeightedGershgorinError,
    };
    use crate::solve::{verification_context, verification_endpoint};

    type Axis = Interval<Decimal>;

    trait Entry {
        fn axes(&self) -> (&Axis, Option<&Axis>);
    }

    impl Entry for Axis {
        fn axes(&self) -> (&Axis, Option<&Axis>) {
            (self, None)
        }
    }

    impl Entry for Complex<Axis> {
        fn axes(&self) -> (&Axis, Option<&Axis>) {
            (&self.re, Some(&self.im))
        }
    }

    fn endpoints(axis: &Axis) -> Result<(Q, Q), VerificationError> {
        let (lo, hi) = axis.as_bounds();
        Ok((verification_endpoint(lo)?, verification_endpoint(hi)?))
    }

    fn rectangle(entry: &impl Entry) -> Result<(Complex<Q>, Complex<Q>), VerificationError> {
        let (re, im) = entry.axes();
        let (a, b) = endpoints(re)?;
        let (c, d) = im.map_or(Ok((Q::ZERO, Q::ZERO)), endpoints)?;
        Ok((Complex::new(a, c), Complex::new(b, d)))
    }

    fn magnitude(entry: &impl Entry, cx: &mut Context) -> Result<Q, VerificationError> {
        let (lo, hi) = rectangle(entry)?;
        let x = (-lo.re).max(hi.re);
        let y = (-lo.im).max(hi.im);
        if x == Q::ZERO {
            return Ok(y);
        }
        if y == Q::ZERO {
            return Ok(x);
        }
        // Each rectangle reaches these two absolute maxima at one
        // corner. Both squares and their sum are terminating decimals.
        // Round only this entry's square root before adding to the row.
        let square = &x * &x + &y * &y;
        let exact = square
            .to_decimal_exact()
            .map_err(|_| VerificationError::Limit)?;
        let upper = cx.sqrt_round(&exact, Rounding::Ceiling).to_rational()?;
        if upper < Q::ZERO || &upper * &upper < square {
            return Err(VerificationError::Arithmetic(ConversionError::Range));
        }
        Ok(upper)
    }

    // Breadth-first search on the closed intersection graph. Each
    // component is one connected set because the regions are convex.
    fn components(regions: &[GershgorinRegion]) -> Result<Vec<Vec<usize>>, VerificationError> {
        let mut groups = Vec::new();
        let mut seen = Vec::new();
        seen.try_reserve_exact(regions.len())
            .map_err(|_| VerificationError::Limit)?;
        seen.resize(regions.len(), false);
        for first in 0..regions.len() {
            if seen[first] {
                continue;
            }
            let mut group = vec![first];
            seen[first] = true;
            let mut index = 0;
            while index < group.len() {
                let region = &regions[group[index]];
                for (j, candidate) in regions.iter().enumerate() {
                    if !seen[j] && region.intersects(candidate) {
                        group.push(j);
                        seen[j] = true;
                    }
                }
                index += 1;
            }
            group.sort_unstable();
            groups.push(group);
        }
        Ok(groups)
    }

    fn weighted<T: Entry>(
        matrix: &impl Index<(usize, usize), Output = T>,
        shape: (usize, usize),
        weights: &[Decimal],
        precision: usize,
    ) -> Result<GershgorinCover, WeightedGershgorinError> {
        let cx = verification_context(shape, None, precision)?;
        if weights.len() != shape.0 {
            return Err(WeightedGershgorinError::Length {
                expected: shape.0,
                actual: weights.len(),
            });
        }
        let mut exact = Vec::new();
        exact
            .try_reserve_exact(shape.0)
            .map_err(|_| VerificationError::Limit)?;
        for (i, weight) in weights.iter().enumerate() {
            if !weight.is_finite() || weight.is_sign_negative() || weight.is_zero() {
                return Err(WeightedGershgorinError::InvalidWeight(i));
            }
            exact.push(verification_endpoint(weight)?);
        }
        Ok(cover(matrix, shape.0, cx, Some(&exact))?)
    }

    fn cover<T: Entry>(
        matrix: &impl Index<(usize, usize), Output = T>,
        n: usize,
        mut cx: Context,
        weights: Option<&[Q]>,
    ) -> Result<GershgorinCover, VerificationError> {
        let mut regions = Vec::new();
        regions
            .try_reserve_exact(n)
            .map_err(|_| VerificationError::Limit)?;
        for i in 0..n {
            let (diagonal_lo, diagonal_hi) = rectangle(&matrix[(i, i)])?;
            let mut radius = Q::ZERO;
            for j in 0..n {
                if i != j {
                    let bound = magnitude(&matrix[(i, j)], &mut cx)?;
                    radius += match weights {
                        None => bound,
                        Some(w) => bound * &w[j],
                    };
                }
            }
            // Divide once per row. All summands before this division
            // are terminating decimals, even for irrational magnitudes
            // bounded from above by a directed decimal square root.
            if let Some(w) = weights {
                radius = radius.checked_div(&w[i])?;
            }
            regions.push(GershgorinRegion {
                diagonal_lo,
                diagonal_hi,
                radius,
            });
        }
        Ok(GershgorinCover {
            components: components(&regions)?,
            regions,
        })
    }

    #[cfg(feature = "ndarray")]
    impl<T: Entry, S: ndarray::Data<Elem = T>> VerifiedGershgorin
        for ndarray::ArrayBase<S, ndarray::Ix2>
    {
        fn verified_gershgorin(
            &self,
            precision: usize,
        ) -> Result<GershgorinCover, VerificationError> {
            let cx = verification_context(self.dim(), None, precision)?;
            cover(self, self.nrows(), cx, None)
        }
    }

    #[cfg(feature = "ndarray")]
    impl<T: Entry, S: ndarray::Data<Elem = T>> VerifiedWeightedGershgorin
        for ndarray::ArrayBase<S, ndarray::Ix2>
    {
        fn verified_weighted_gershgorin(
            &self,
            weights: &[Decimal],
            precision: usize,
        ) -> Result<GershgorinCover, WeightedGershgorinError> {
            weighted(self, self.dim(), weights, precision)
        }
    }

    #[cfg(feature = "nalgebra")]
    impl<
        T: Entry + nalgebra::Scalar,
        R: nalgebra::Dim,
        C: nalgebra::Dim,
        S: nalgebra::Storage<T, R, C>,
    > VerifiedGershgorin for nalgebra::Matrix<T, R, C, S>
    {
        fn verified_gershgorin(
            &self,
            precision: usize,
        ) -> Result<GershgorinCover, VerificationError> {
            let cx = verification_context(self.shape(), None, precision)?;
            cover(self, self.nrows(), cx, None)
        }
    }

    #[cfg(feature = "nalgebra")]
    impl<
        T: Entry + nalgebra::Scalar,
        R: nalgebra::Dim,
        C: nalgebra::Dim,
        S: nalgebra::Storage<T, R, C>,
    > VerifiedWeightedGershgorin for nalgebra::Matrix<T, R, C, S>
    {
        fn verified_weighted_gershgorin(
            &self,
            weights: &[Decimal],
            precision: usize,
        ) -> Result<GershgorinCover, WeightedGershgorinError> {
            weighted(self, self.shape(), weights, precision)
        }
    }
}
