//! Construct disjoint simple-root disks around supplied approximations.

use alloc::vec::Vec;

use super::MAX_DISKS;
use crate::{
    Ball, Complex, Context, Decimal,
    real::{Bounds, ComplexBallPolynomial, RealError, complex_polynomial::context},
};

mod correction;

/// Maximum number of radius reductions at each supplied center.
const MAX_HALVINGS: usize = 8;

impl ComplexBallPolynomial {
    /// Certify approximate complex roots by constructing one disk per center.
    ///
    /// Supply one finite decimal center per root, in any order. On success
    /// the returned positive radii in that same order form pairwise disjoint
    /// closed disks. Every polynomial in the coefficient boxes has exactly
    /// one simple root inside each disk, no boundary roots and no other
    /// roots. A nonzero constant with no centers returns an empty vector.
    ///
    /// Start at a quarter of each center's nearest neighbor distance in
    /// the maximum norm. For a lone center use a linear residual bound.
    /// Try up to `max_halvings` smaller radii per center. A zero budget
    /// still checks the initial disks. The centers never move.
    ///
    /// `None` is inconclusive. This includes duplicate centers, a mismatch
    /// in degree, a leading box containing zero and an unsuccessful search.
    /// Retry with better approximations or higher precision, or check
    /// individual disks directly with [`Self::certify_root_cover_at`].
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal};
    /// use numkit::real::{ComplexBallPolynomial, RealError};
    ///
    /// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
    /// let one = Complex::new(Ball::new(Decimal::ONE, Decimal::ZERO)?, zero.clone());
    /// let z = Complex::new(zero.clone(), zero);
    /// let p = ComplexBallPolynomial::new(&[one.clone(), z, one])?;
    /// let centers = [-9, 9].map(|y| Complex::new(Decimal::ZERO, Decimal::new(y, 1)));
    /// let radii = p.certify_simple_roots_at(&centers, 2, 16)?.ok_or(RealError::Unresolved)?;
    /// assert_eq!(radii, [Decimal::new(45, 2), Decimal::new(45, 2)]);
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for more than 64 centers, more than
    /// eight halvings or precision outside 1 through 4096 digits.
    /// Nonfinite coordinates give [`RealError::Domain`]. Arithmetic
    /// limits, including intermediate distance calculations, propagate.
    pub fn certify_simple_roots_at(
        &self,
        centers: &[Complex<Decimal>],
        max_halvings: usize,
        precision: usize,
    ) -> Result<Option<Vec<Decimal>>, RealError> {
        let mut cx = context(precision, 0)?;
        if centers.len() > MAX_DISKS || max_halvings > MAX_HALVINGS {
            return Err(RealError::Limit);
        }
        if centers
            .iter()
            .any(|z| !z.re.is_finite() || !z.im.is_finite())
        {
            return Err(RealError::Domain);
        }
        let Some(leading) = self.coefficients().first() else {
            return Ok(None);
        };
        if leading.contains_zero() || centers.len() + 1 != self.coefficients().len() {
            return Ok(None);
        }

        let mut disks = Vec::with_capacity(centers.len());
        for (i, center) in centers.iter().enumerate() {
            let radius = if centers.len() == 1 {
                linear_radius(self, leading, center, precision, &mut cx)?
            } else {
                initial_radius(centers, i, &mut cx)?
            };
            let Some(radius) = radius else {
                return Ok(None);
            };
            disks.push((center.clone(), radius));
        }

        if max_halvings != 0 {
            for (center, radius) in &mut disks {
                if !try_radii(self, center, radius, max_halvings, precision, &mut cx)? {
                    return Ok(None);
                }
            }
        }
        let report = self.certify_root_cover_at(&disks, precision)?;
        if !report.complete || !report.counts.iter().all(|k| *k == Some(1)) {
            return Ok(None);
        }
        Ok(Some(disks.into_iter().map(|(_, r)| r).collect()))
    }
}

/// Represent an exact complex center with two zero-radius balls.
fn point(z: &Complex<Decimal>) -> Result<Complex<Ball<Decimal>>, RealError> {
    Ok(Complex::new(
        Ball::new(z.re.clone(), Decimal::ZERO)?,
        Ball::new(z.im.clone(), Decimal::ZERO)?,
    ))
}

/// For P(z) = a z + b, the root distance is |P(c)| / |a|.
fn linear_radius(
    p: &ComplexBallPolynomial,
    leading: &Complex<Ball<Decimal>>,
    center: &Complex<Decimal>,
    precision: usize,
    cx: &mut Context,
) -> Result<Option<Decimal>, RealError> {
    let slope = leading.abs_with(cx)?.interval_with(cx)?;
    if slope.as_bounds().0 <= &Decimal::ZERO {
        return Ok(None);
    }
    let value = p.evaluate_at(&point(center)?, precision)?;
    let residual = value.abs_with(cx)?.interval_with(cx)?;
    let distance = residual.div_with(&slope, cx)?;
    let two = Bounds::singleton(Decimal::from(2))?;
    let radius = distance.mul_with(&two, cx)?.into_bounds().1;
    if radius.is_zero() {
        return Ok(Some(Decimal::ONE));
    }
    Ok(Some(radius))
}

/// Round the absolute difference of two coordinates downward.
fn gap(a: &Decimal, b: &Decimal, cx: &mut Context) -> Result<Decimal, RealError> {
    let (hi, lo) = if a >= b { (a, b) } else { (b, a) };
    let x = Bounds::singleton(hi.clone())?;
    let y = Bounds::singleton(lo.clone())?;
    Ok(x.sub_with(&y, cx)?.into_bounds().0)
}

/// Use one quarter of the minimum distance in the maximum norm.
#[expect(
    clippy::indexing_slicing,
    reason = "the caller enumerates this same slice of centers"
)]
fn initial_radius(
    centers: &[Complex<Decimal>],
    index: usize,
    cx: &mut Context,
) -> Result<Option<Decimal>, RealError> {
    let a = &centers[index];
    let mut distance = None;
    for (j, b) in centers.iter().enumerate() {
        if j == index {
            continue;
        }
        let x = gap(&a.re, &b.re, cx)?;
        let y = gap(&a.im, &b.im, cx)?;
        let d = if x > y { x } else { y };
        if distance.as_ref().is_none_or(|old| &d < old) {
            distance = Some(d);
        }
    }
    let Some(d) = distance else {
        return Ok(None);
    };
    let four = Bounds::singleton(Decimal::from(4))?;
    let r = Bounds::singleton(d)?.div_with(&four, cx)?.into_bounds().0;
    Ok((r > Decimal::ZERO).then_some(r))
}

/// Reuse the Taylor shift for all trials at this center. Final certification
/// uses the original polynomial and the public cover test.
fn try_radii(
    p: &ComplexBallPolynomial,
    center: &Complex<Decimal>,
    radius: &mut Decimal,
    budget: usize,
    precision: usize,
    cx: &mut Context,
) -> Result<bool, RealError> {
    let origin = Complex::new(Decimal::ZERO, Decimal::ZERO);
    let shifted;
    let local = if center == &origin {
        p
    } else {
        shifted = p.taylor_shift_at(&point(center)?, precision)?;
        &shifted
    };
    let two = Bounds::singleton(Decimal::from(2))?;
    for _ in 0..budget {
        match local.count_roots_in_disk_at(&origin, radius, precision)? {
            Some(1) => return Ok(true),
            Some(0) => return Ok(false),
            _ => {}
        }
        let r = Bounds::singleton(radius.clone())?;
        let trial = r.div_with(&two, cx)?.into_bounds().0;
        if trial <= Decimal::ZERO || trial >= *radius {
            return Ok(false);
        }
        *radius = trial;
    }
    // The final permitted radius is checked by certify_root_cover_at.
    Ok(true)
}
