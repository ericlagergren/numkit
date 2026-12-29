//! Complete covers of the roots of finite complex polynomial families.
use alloc::vec::Vec;

use crate::{
    Complex, Context, Decimal,
    real::{Bounds, ComplexBallPolynomial, RealError, complex_polynomial::context},
};

mod simple_roots;

/// Most disks in one cover.
const MAX_DISKS: usize = 64;

/// A disk-by-disk certificate report in the original input order.
///
/// Retain the supplied disks alongside the report. A false flag means
/// that the corresponding property has not been established.
#[derive(Clone, Debug, PartialEq, Eq)]
#[must_use]
pub struct DiskCover {
    /// `Some(k)` certifies k interior roots counting multiplicity and no
    /// boundary root. `Some(0)` excludes all roots from the closed disk.
    /// `None` leaves the count and boundary unresolved.
    pub counts: Vec<Option<usize>>,
    /// True if all supplied closed disks are certified pairwise disjoint,
    /// including those with zero or unresolved counts.
    pub disjoint: bool,
    /// True if the disks are certified disjoint, every count is known
    /// and their sum equals the common degree of all allowed polynomials.
    pub complete: bool,
}

impl ComplexBallPolynomial {
    /// Check up to 64 candidate disks for a complete cover of all roots.
    ///
    /// Each pair supplies an exact decimal center and radius. Individual
    /// [counts](Self::count_roots_in_disk_at) remain valid even if some
    /// disks overlap or coverage is incomplete. Add the counts only when
    /// disjointness is certified. Zero-count disks are allowed and still
    /// participate in the disjointness test.
    ///
    /// A constant family excluding zero has a complete empty cover. A
    /// leading coefficient box containing zero prevents certification of
    /// a common degree, including for the zero polynomial.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal};
    /// use numkit::real::ComplexBallPolynomial;
    ///
    /// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
    /// let one = Complex::new(Ball::new(Decimal::ONE, Decimal::ZERO)?, zero.clone());
    /// let z = Complex::new(zero.clone(), zero);
    /// let p = ComplexBallPolynomial::new(&[one.clone(), z, one])?;
    /// let disks = [-Decimal::ONE, Decimal::ONE].map(|y| {
    ///     (Complex::new(Decimal::ZERO, y), Decimal::new(5, 1))
    /// });
    /// let report = p.certify_root_cover_at(&disks, 16)?;
    /// assert_eq!(report.counts, [Some(1), Some(1)]);
    /// assert!(report.complete);
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for more than 64 disks or precision
    /// outside 1 through 4096 digits, and [`RealError::Domain`] for
    /// nonfinite coordinates or nonpositive or nonfinite radii.
    /// Arithmetic limits, including unrepresentable squares, propagate.
    pub fn certify_root_cover_at(
        &self,
        disks: &[(Complex<Decimal>, Decimal)],
        precision: usize,
    ) -> Result<DiskCover, RealError> {
        let mut cx = context(precision, 0)?;
        if disks.len() > MAX_DISKS {
            return Err(RealError::Limit);
        }
        let mut counts = Vec::with_capacity(disks.len());
        for (center, radius) in disks {
            counts.push(self.count_roots_in_disk_at(center, radius, precision)?);
        }
        let disjoint = separated(disks, &mut cx)?;
        let leading = self.coefficients().first();
        let total: Option<usize> = counts.iter().copied().sum();
        let complete = disjoint
            && leading.is_some_and(|a| !a.contains_zero())
            && total == self.coefficients().len().checked_sub(1);
        Ok(DiskCover {
            counts,
            disjoint,
            complete,
        })
    }
}

/// Whether every pair of disks is certainly disjoint.
/// Strict > separates the closed disks. Touching and insufficient
/// precision are both inconclusive. No root counts enter this test.
fn separated(disks: &[(Complex<Decimal>, Decimal)], cx: &mut Context) -> Result<bool, RealError> {
    for (i, (a, r)) in disks.iter().enumerate() {
        let x = Bounds::singleton(a.re.clone())?;
        let y = Bounds::singleton(a.im.clone())?;
        let radius = Bounds::singleton(r.clone())?;
        for (b, s) in disks.iter().take(i) {
            let dx = x.sub_with(&Bounds::singleton(b.re.clone())?, cx)?;
            let dy = y.sub_with(&Bounds::singleton(b.im.clone())?, cx)?;
            let sum = radius.add_with(&Bounds::singleton(s.clone())?, cx)?;
            let distance = dx.square_with(cx)?.add_with(&dy.square_with(cx)?, cx)?;
            if distance.as_bounds().0 <= sum.square_with(cx)?.as_bounds().1 {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

mod clusters;
pub use clusters::RootClusters;
