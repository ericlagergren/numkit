//! Exact inertia bounds via comparison in the positive semidefinite order.
use core::{fmt, ops::RangeInclusive};

use numkit::Decimal;

use crate::VerificationError;

mod singular;
pub use singular::{SingularCountBounds, SingularCountError, VerifiedSingularCounts};

/// Eigenvalue counts of A − shift I, including multiplicities.
///
/// Each range applies to every symmetric matrix A in the family.
/// Endpoints may overestimate what is attainable. Point inputs give
/// exact counts even for repeated eigenvalues or singular matrices.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct InertiaBounds {
    /// Number of eigenvalues of A strictly below the shift.
    pub negative: RangeInclusive<usize>,
    /// Number of eigenvalues of A exactly equal to the shift.
    pub zero: RangeInclusive<usize>,
    /// Number of eigenvalues of A strictly above the shift.
    pub positive: RangeInclusive<usize>,
}

/// Failure to bound the inertia of a symmetric matrix family.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum InertiaError {
    /// The shift is infinite or NaN.
    NonFiniteShift,
    /// Real intervals differ at transpose positions, complex boxes
    /// are not conjugates or a diagonal box has nonzero imaginary range.
    NotSymmetric {
        /// Zero-based row on or below the diagonal.
        row: usize,
        /// Zero-based column on or below the diagonal.
        column: usize,
    },
    /// Shape, size or exact conversion failure.
    Verification(VerificationError),
}

impl fmt::Display for InertiaError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonFiniteShift => f.write_str("inertia requires a finite shift"),
            Self::NotSymmetric { row, column } => {
                write!(f, "interval symmetry violated at ({row}, {column})")
            }
            Self::Verification(e) => e.fmt(f),
        }
    }
}

impl core::error::Error for InertiaError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Verification(e) => Some(e),
            _ => None,
        }
    }
}

impl From<VerificationError> for InertiaError {
    fn from(error: VerificationError) -> Self {
        Self::Verification(error)
    }
}

/// Bound the inertia of real symmetric matrices of `Interval<Decimal>`.
pub trait VerifiedInertia {
    /// Count eigenvalues relative to `shift` using exact rational arithmetic.
    /// Each pair of mirrored entries shares one choice in its common
    /// interval. All other choices are independent. At a zero shift,
    /// a lower bound of n on the positive count proves positive definiteness
    /// for the whole order-n family. An empty matrix has zero counts.
    ///
    /// # Errors
    ///
    /// Rejects nonsquare or asymmetric matrices and nonfinite shifts.
    /// Exact arithmetic errors propagate.
    fn verified_inertia(&self, shift: &Decimal) -> Result<InertiaBounds, InertiaError>;
}

pub(crate) mod hermitian;

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod kernel {
    use core::ops::Index;

    use numkit::{Interval, Rational as Q};

    use super::{Decimal, InertiaBounds, InertiaError, VerificationError, VerifiedInertia};
    use crate::{SolveError, solve::verification_endpoint};

    type Entry = Interval<Decimal>;
    type Outcome = Result<InertiaBounds, InertiaError>;

    #[derive(Clone, Copy)]
    struct Signs {
        negative: usize,
        positive: usize,
    }

    // Simultaneous row and column permutation preserves inertia.
    fn exchange(a: &mut [Q], n: usize, x: usize, y: usize) {
        if x != y {
            for i in 0..n {
                a.swap(n * x + i, n * y + i);
            }
            for i in 0..n {
                a.swap(n * i + x, n * i + y);
            }
        }
    }

    fn signs(mut a: Vec<Q>, n: usize) -> Result<Signs, VerificationError> {
        let mut result = Signs {
            negative: 0,
            positive: 0,
        };
        let mut k = 0;
        while k < n {
            // Split off a nonsingular block by symmetric congruence.
            // With no nonzero diagonal, any b ≠ 0 gives a block
            // [[0,b],[b,0]] with one sign of each kind.
            let last = if let Some(p) = (k..n).find(|&p| a[n * p + p] != Q::ZERO) {
                exchange(&mut a, n, k, p);
                if a[n * k + k] < Q::ZERO {
                    result.negative += 1;
                } else {
                    result.positive += 1;
                }
                k
            } else {
                let pair = (k..n).find_map(|i| {
                    (i + 1..n)
                        .find(|&j| a[n * i + j] != Q::ZERO)
                        .map(|j| (i, j))
                });
                let Some((p, q)) = pair else {
                    break; // The trailing matrix is zero.
                };
                exchange(&mut a, n, k, p);
                exchange(&mut a, n, k + 1, q);
                result.negative += 1;
                result.positive += 1;
                k + 1
            };

            // Schur complement C − B P⁻¹ Bᵀ. For a two-row pivot,
            // applying P⁻¹ swaps the coordinates and divides by b.
            for i in last + 1..n {
                let pivot = &a[n * k + last];
                let first = a[n * i + k].checked_div(pivot)?;
                let second = if k == last {
                    Q::ZERO
                } else {
                    a[n * i + last].checked_div(pivot)?
                };
                if first == Q::ZERO && second == Q::ZERO {
                    continue;
                }
                for j in i..n {
                    let mut term = &first * &a[n * last + j];
                    if k != last {
                        term += &second * &a[n * k + j];
                    }
                    a[n * i + j] -= term;
                    if j != i {
                        a[n * j + i] = a[n * i + j].clone();
                    }
                }
            }
            k = last + 1;
        }
        Ok(result)
    }

    pub(super) fn verify(
        (rows, columns): (usize, usize),
        a: &impl Index<(usize, usize), Output = Entry>,
        shift: &Decimal,
    ) -> Outcome {
        if rows != columns {
            return Err(VerificationError::System(SolveError::NonSquare { rows, columns }).into());
        }
        let n = rows;
        let len = n.checked_mul(n).ok_or(VerificationError::Limit)?;
        if !shift.is_finite() {
            return Err(InertiaError::NonFiniteShift);
        }
        let shift = verification_endpoint(shift)?;
        let half = Q::new(1, 2).map_err(VerificationError::from)?;
        let mut mid = Vec::new();
        mid.try_reserve_exact(len)
            .map_err(|_| VerificationError::Limit)?;
        let mut radii = Vec::new();
        radii
            .try_reserve_exact(n)
            .map_err(|_| VerificationError::Limit)?;
        radii.resize(n, Q::ZERO);
        for i in 0..n {
            for j in 0..n {
                let (lo, hi) = a[(i, j)].as_bounds();
                let (lo, hi) = (verification_endpoint(lo)?, verification_endpoint(hi)?);
                if j < i && a[(i, j)] != a[(j, i)] {
                    return Err(InertiaError::NotSymmetric { row: i, column: j });
                }
                mid.push((&lo + &hi) * &half);
                radii[i] += (hi - lo) * &half;
            }
            mid[n * i + i] -= &shift;
        }
        compare_shifted(mid, &radii)
    }

    // The shifted midpoint is symmetric and stored in row-major order.
    pub(super) fn compare_shifted(mut mid: Vec<Q>, radii: &[Q]) -> Outcome {
        let n = radii.len();
        debug_assert_eq!(mid.len(), n * n);
        // For symmetric perturbations F bounded entrywise by the radii,
        // 2|xᵢ xⱼ| ≤ xᵢ² + xⱼ² gives −D ⪯ F ⪯ D, where D is the
        // diagonal of row sums. Ordered eigenvalues are monotone in ⪯.
        let (lower, upper) = if radii.iter().all(|r| r == &Q::ZERO) {
            let exact = signs(mid, n)?;
            (exact, exact)
        } else {
            let mut lo = mid.clone();
            for (i, r) in radii.iter().enumerate() {
                lo[n * i + i] -= r;
                mid[n * i + i] += r;
            }
            (signs(lo, n)?, signs(mid, n)?)
        };
        // The maxima of the two strict counts need not be simultaneous.
        let min_zero = n.saturating_sub(lower.negative + upper.positive);
        let max_zero = n - upper.negative - lower.positive;
        Ok(InertiaBounds {
            negative: upper.negative..=lower.negative,
            zero: min_zero..=max_zero,
            positive: lower.positive..=upper.positive,
        })
    }

    #[cfg(feature = "ndarray")]
    impl<S: ndarray::Data<Elem = Entry>> VerifiedInertia for ndarray::ArrayBase<S, ndarray::Ix2> {
        fn verified_inertia(&self, shift: &Decimal) -> Outcome {
            verify(self.dim(), self, shift)
        }
    }

    #[cfg(feature = "nalgebra")]
    impl<R: nalgebra::Dim, C: nalgebra::Dim, S: nalgebra::Storage<Entry, R, C>> VerifiedInertia
        for nalgebra::Matrix<Entry, R, C, S>
    {
        fn verified_inertia(&self, shift: &Decimal) -> Outcome {
            verify(self.shape(), self, shift)
        }
    }
}
