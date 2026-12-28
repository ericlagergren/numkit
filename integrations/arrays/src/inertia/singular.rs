//! Singular value counts from the inertia of a symmetric dilation.
use core::{fmt, ops::RangeInclusive};

use super::{Decimal, InertiaError};

/// Bounds on counts of singular values relative to a nonnegative threshold.
///
/// Count min(rows, columns) singular values including zeros and repeated
/// values. Point matrices give exact counts. For interval families each
/// range encloses all possibilities and may be conservative.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SingularCountBounds {
    /// Count strictly below the threshold.
    pub below: RangeInclusive<usize>,
    /// Count equal to the threshold.
    pub equal: RangeInclusive<usize>,
    /// Count strictly above the threshold. At threshold zero this is rank.
    pub above: RangeInclusive<usize>,
}

/// Failure to verify counts at the given threshold.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SingularCountError {
    /// The threshold is negative or nonfinite.
    InvalidThreshold,
    /// The symmetric dilation exceeds an inertia limit or arithmetic failed.
    Inertia(InertiaError),
}

impl fmt::Display for SingularCountError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidThreshold => f.write_str("expected a finite nonnegative threshold"),
            Self::Inertia(e) => e.fmt(f),
        }
    }
}

impl core::error::Error for SingularCountError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::InvalidThreshold => None,
            Self::Inertia(e) => Some(e),
        }
    }
}

impl From<InertiaError> for SingularCountError {
    fn from(error: InertiaError) -> Self {
        Self::Inertia(error)
    }
}

/// Verify singular value counts of real rectangular `Interval<Decimal>` matrices.
pub trait VerifiedSingularCounts {
    /// Count singular values relative to `threshold` using the exact
    /// rational inertia kernel. Each input entry varies independently.
    /// The symmetric dilation uses the same choice in both copies.
    /// A zero dimension gives three zero counts.
    ///
    /// # Errors
    ///
    /// Rejects negative or nonfinite thresholds and matrices with
    /// rows + columns greater than 32. Nonzero endpoints and thresholds
    /// require at most 1,024 coefficient digits, adjusted exponent below
    /// 1,024 and scale at most 1,024. Arithmetic errors propagate.
    fn verified_singular_counts(
        &self,
        threshold: &Decimal,
    ) -> Result<SingularCountBounds, SingularCountError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod kernel {
    use core::ops::Index;

    use numkit::Interval;

    use super::{
        Decimal, InertiaError, SingularCountBounds, SingularCountError, VerifiedSingularCounts,
    };
    use crate::{VerificationError, inertia::kernel::verify};

    type Entry = Interval<Decimal>;
    type Outcome = Result<SingularCountBounds, SingularCountError>;

    // A lazy view of [[0,A],[Aᵀ,0]], with both mirrored positions
    // referring to the very same interval.
    struct Dilation<'a, M> {
        matrix: &'a M,
        rows: usize,
        zero: Entry,
    }

    impl<M: Index<(usize, usize), Output = Entry>> Index<(usize, usize)> for Dilation<'_, M> {
        type Output = Entry;

        fn index(&self, (i, j): (usize, usize)) -> &Self::Output {
            match (i < self.rows, j < self.rows) {
                (true, false) => &self.matrix[(i, j - self.rows)],
                (false, true) => &self.matrix[(j, i - self.rows)],
                _ => &self.zero,
            }
        }
    }

    fn counts(
        (rows, columns): (usize, usize),
        matrix: &impl Index<(usize, usize), Output = Entry>,
        threshold: &Decimal,
    ) -> Outcome {
        if !threshold.is_finite() || threshold < &Decimal::ZERO {
            return Err(SingularCountError::InvalidThreshold);
        }
        let n = rows
            .checked_add(columns)
            .ok_or(InertiaError::Verification(VerificationError::Limit))?;
        let zero = Entry::singleton(Decimal::ZERO)
            .map_err(VerificationError::from)
            .map_err(InertiaError::from)?;
        let h = Dilation { matrix, rows, zero };
        let result = verify((n, n), &h, threshold)?;
        let k = rows.min(columns);

        // At zero the strict counts of either sign equal the rank.
        // Extra structural zeros and doubled zero singular values must
        // be removed before reporting multiplicities in the smaller list.
        if threshold.is_zero() {
            let lo = *result.negative.start().max(result.positive.start());
            let hi = k.min(*result.negative.end().min(result.positive.end()));
            return Ok(SingularCountBounds {
                below: 0..=0,
                equal: k - hi..=k - lo,
                above: lo..=hi,
            });
        }

        // Every −σ (including a zero partner) and all |rows−columns|
        // structural zeros are strictly below the positive threshold.
        let offset = rows.max(columns);
        let below_min = result.negative.start().saturating_sub(offset);
        let below_max = result.negative.end().saturating_sub(offset);
        let above_min = *result.positive.start();
        let above_max = k.min(*result.positive.end());
        Ok(SingularCountBounds {
            below: below_min..=below_max,
            equal: k.saturating_sub(below_max + above_max)..=k - below_min - above_min,
            above: above_min..=above_max,
        })
    }

    #[cfg(feature = "ndarray")]
    impl<S: ndarray::Data<Elem = Entry>> VerifiedSingularCounts
        for ndarray::ArrayBase<S, ndarray::Ix2>
    {
        fn verified_singular_counts(&self, threshold: &Decimal) -> Outcome {
            counts(self.dim(), self, threshold)
        }
    }

    #[cfg(feature = "nalgebra")]
    impl<R: nalgebra::Dim, C: nalgebra::Dim, S: nalgebra::Storage<Entry, R, C>>
        VerifiedSingularCounts for nalgebra::Matrix<Entry, R, C, S>
    {
        fn verified_singular_counts(&self, threshold: &Decimal) -> Outcome {
            counts(self.shape(), self, threshold)
        }
    }
}
