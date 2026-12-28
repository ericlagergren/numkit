//! Uniform disk counts by strict dominance of one translated term.

use alloc::borrow::Cow;

use super::{Coefficient, ComplexBallPolynomial, RealError, context};
use crate::{Ball, Complex, Context, Decimal, real::Bounds};

/// Most radius halvings a caller can request.
const MAX_HALVINGS: usize = 64;

/// A certified disk with the same center and interior roots, including
/// multiplicities, as the original certified disk.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct DiskRefinement {
    /// Positive retained radius, no larger than the input radius.
    pub radius: Decimal,
    /// Common interior count of the original and retained disks.
    pub count: usize,
    /// Number of accepted radius reductions, excluding any rejected trial.
    pub halvings: usize,
    /// Why the retained disk was returned.
    pub stop: DiskRefinementStop,
}

/// Reason for stopping a [disk refinement](DiskRefinement).
#[derive(Clone, Debug, PartialEq)]
pub enum DiskRefinementStop {
    /// The original closed disk was certified empty.
    Empty,
    /// All permitted reductions succeeded, possibly with a zero budget.
    Budget,
    /// No positive smaller radius was obtained by rounding half downward.
    Resolution,
    /// The strict dominance test could not certify the trial circle.
    Inconclusive {
        /// Rejected radius. No boundary or root count is asserted here.
        radius: Decimal,
    },
    /// The smaller disk would discard at least one of the original roots.
    FewerRoots {
        /// Rejected radius with a certified smaller count.
        radius: Decimal,
        /// Certified count inside the rejected disk.
        count: usize,
    },
}

impl ComplexBallPolynomial {
    /// Try to certify a common root count for all polynomials in the
    /// coefficient boxes, using a sufficient test from Rouché's theorem.
    ///
    /// `Some(k)` proves exactly k roots counted with multiplicity in the
    /// open disk, and no roots on its boundary. `Some(0)` excludes roots
    /// from the closed disk. `None` is inconclusive, including for the
    /// zero polynomial. It makes no claim about roots on the circle.
    ///
    /// The center and radius are exact decimal inputs. Translate the
    /// polynomial by the center, then seek one term whose modulus on
    /// the circle strictly exceeds the sum of all other term moduli.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal};
    /// use numkit::real::ComplexBallPolynomial;
    ///
    /// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
    /// let unit = Complex::new(Ball::new(Decimal::ONE, Decimal::ZERO)?, zero.clone());
    /// let z = Complex::new(zero.clone(), zero);
    /// let p = ComplexBallPolynomial::new(&[unit.clone(), z, unit])?;
    /// let center = Complex::new(Decimal::ZERO, Decimal::ZERO);
    /// // z² + 1 has both roots inside the larger disk.
    /// assert_eq!(p.count_roots_in_disk_at(&center, &Decimal::from(2), 16)?, Some(2));
    /// assert_eq!(p.count_roots_in_disk_at(&center, &Decimal::ONE, 16)?, None);
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for precision outside 1 through 4096
    /// digits and [`RealError::Domain`] for nonfinite coordinates or a
    /// nonpositive or nonfinite radius. Propagates arithmetic limits.
    pub fn count_roots_in_disk_at(
        &self,
        center: &Complex<Decimal>,
        radius: &Decimal,
        precision: usize,
    ) -> Result<Option<usize>, RealError> {
        let mut cx = context(precision, 0)?;
        let p = self.shifted_for_disk(center, radius, precision)?;
        dominance(&p, radius, &mut cx)
    }

    /// Certify the original root count and try up to `budget` radius
    /// halvings about the same exact center. Each positive trial radius
    /// is rounded down at the requested precision. A smaller disk is
    /// retained only after certifying the original count again.
    ///
    /// `None` means the original [count](Self::count_roots_in_disk_at)
    /// was inconclusive. An original count of zero gives a report with
    /// the unchanged radius and [`DiskRefinementStop::Empty`]. Otherwise
    /// the report always describes the last accepted disk, including
    /// when a trial fails or the budget is zero.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal};
    /// use numkit::real::{ComplexBallPolynomial, DiskRefinementStop, RealError};
    ///
    /// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
    /// let one = Complex::new(Ball::new(Decimal::ONE, Decimal::ZERO)?, zero.clone());
    /// let f = ComplexBallPolynomial::new(&[one, Complex::new(zero.clone(), zero)])?;
    /// let center = Complex::new(Decimal::ZERO, Decimal::ZERO);
    /// let report = f.refine_root_disk_at(&center, &Decimal::ONE, 3, 16)?
    ///     .ok_or(RealError::Unresolved)?;
    /// assert_eq!(report.radius, Decimal::new(125, 3));
    /// assert_eq!(report.count, 1);
    /// assert_eq!(report.stop, DiskRefinementStop::Budget);
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for a budget above 64. Precision,
    /// domain and arithmetic errors are as for [`Self::count_roots_in_disk_at`].
    pub fn refine_root_disk_at(
        &self,
        center: &Complex<Decimal>,
        radius: &Decimal,
        budget: usize,
        precision: usize,
    ) -> Result<Option<DiskRefinement>, RealError> {
        let mut cx = context(precision, 0)?;
        if budget > MAX_HALVINGS {
            return Err(RealError::Limit);
        }
        let p = self.shifted_for_disk(center, radius, precision)?;
        let Some(count) = dominance(&p, radius, &mut cx)? else {
            return Ok(None);
        };
        let mut report = DiskRefinement {
            radius: radius.clone(),
            count,
            halvings: 0,
            stop: DiskRefinementStop::Budget,
        };
        if count == 0 {
            report.stop = DiskRefinementStop::Empty;
            return Ok(Some(report));
        }

        let two = Bounds::singleton(Decimal::from(2))?;
        for _ in 0..budget {
            let current = Bounds::singleton(report.radius.clone())?;
            let radius = current.div_with(&two, &mut cx)?.into_bounds().0;
            if radius <= Decimal::ZERO || radius >= report.radius {
                report.stop = DiskRefinementStop::Resolution;
                break;
            }
            match dominance(&p, &radius, &mut cx)? {
                Some(n) if n == count => {
                    report.radius = radius;
                    report.halvings += 1;
                }
                Some(count) => {
                    report.stop = DiskRefinementStop::FewerRoots { radius, count };
                    break;
                }
                None => {
                    report.stop = DiskRefinementStop::Inconclusive { radius };
                    break;
                }
            }
        }
        Ok(Some(report))
    }

    /// Move the center of a valid disk to the origin.
    fn shifted_for_disk(
        &self,
        center: &Complex<Decimal>,
        radius: &Decimal,
        precision: usize,
    ) -> Result<Cow<'_, Self>, RealError> {
        if !center.re.is_finite()
            || !center.im.is_finite()
            || !radius.is_finite()
            || radius <= &Decimal::ZERO
        {
            return Err(RealError::Domain);
        }
        if center.re.is_zero() && center.im.is_zero() {
            return Ok(Cow::Borrowed(self));
        }
        let shift = Coefficient::new(
            Ball::new(center.re.clone(), Decimal::ZERO)?,
            Ball::new(center.im.clone(), Decimal::ZERO)?,
        );
        Ok(Cow::Owned(self.taylor_shift_at(&shift, precision)?))
    }
}

/// The power whose term exceeds the sum of all others at |z| = `radius`,
/// if there is one.
fn dominance(
    p: &ComplexBallPolynomial,
    radius: &Decimal,
    cx: &mut Context,
) -> Result<Option<usize>, RealError> {
    let r = Bounds::singleton(radius.clone())?;
    let mut power = Bounds::singleton(Decimal::ONE)?;
    let mut best = Bounds::singleton(Decimal::ZERO)?;
    let mut others = best.clone();
    let mut degree = 0;
    for (k, c) in p.coefficients.iter().rev().enumerate() {
        if k != 0 {
            power = power.mul_with(&r, cx)?;
        }
        let magnitude = c.abs_with(cx)?.interval_with(cx)?;
        let mut term = magnitude.mul_with(&power, cx)?;
        // Only a term with the greatest lower bound can pass. Accumulate
        // every other term directly, avoiding any rounded subtraction.
        if term.as_bounds().0 > best.as_bounds().0 {
            core::mem::swap(&mut term, &mut best);
            degree = k;
        }
        others = others.add_with(&term, cx)?;
    }
    Ok((best.as_bounds().0 > others.as_bounds().1).then_some(degree))
}

mod graeffe;
