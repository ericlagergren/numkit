//! Half-step beta densities on the original unit interval.

use super::{Law, pair, point, shapes};
use crate::{
    Context, Decimal,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// The derivative has the sign of (i−2)(1−x) − (j−2)x. When both
/// factors are negative the stationary point is a minimum at 1/2.
fn stationary(i: u32, j: u32, cx: &mut Context) -> Result<Option<(Bounds, Bounds)>, RealError> {
    let (u, v) = match (i, j) {
        (1, 1) => (1, 1),
        (3.., 3..) => (i - 2, j - 2),
        _ => return Ok(None),
    };
    let total = point(u + v)?;
    let x = point(u)?.div_with(&total, cx)?;
    let y = point(v)?.div_with(&total, cx)?;
    Ok(Some((x, y)))
}

impl RealSet {
    /// Enclose the beta density at a measured argument with fixed
    /// decimal shapes. Integer shapes use [`Self::beta_pdf_at`].
    /// The density is zero outside [0, 1]. At zero use the right limit
    /// and at one the left limit, excluding an infinite endpoint.
    /// Approaching an excluded endpoint from inside gives a partial
    /// upper ray. Touching it only from outside gives a partial zero.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, PartialRange, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(-Decimal::ONE, Decimal::ONE)?);
    /// let half = Decimal::new(5, 1);
    /// let image = x.beta_density_at(&half, &Decimal::ONE, 16)?;
    /// assert_eq!(image, SetImage::Partial(PartialRange::AtLeast(Decimal::ZERO)));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The parameter, precision and projection limits of [`Self::beta_cdf_at`]
    /// apply. A divisor that cannot be separated from zero returns
    /// [`RealError::Unresolved`]. Arithmetic errors propagate.
    pub fn beta_density_at(
        &self,
        a: &Decimal,
        b: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        let (i, j) = shapes(a, b, precision)?;
        if i.is_multiple_of(2) && j.is_multiple_of(2) {
            return self.beta_pdf_at(i / 2, j / 2, precision);
        }
        let Some((lo, hi, exterior)) = self.probability_range()? else {
            return Ok(if matches!(self, Self::Empty) {
                SetImage::Empty
            } else {
                SetImage::Defined(point(0)?)
            });
        };
        let mut cx = Context::new(precision + 24).map_err(|_| RealError::Limit)?;
        let left = pair(&lo, cx.precision())?;
        let right = if lo == hi {
            left.clone()
        } else {
            pair(&hi, cx.precision())?
        };
        let lower_pole = i == 1 && left.0.contains_zero();
        let upper_pole = j == 1 && right.1.contains_zero();
        if (lower_pole && right.0.contains_zero()) || (upper_pole && left.1.contains_zero()) {
            return Ok(if exterior {
                SetImage::Partial(PartialRange::Bounded(point(0)?))
            } else {
                SetImage::Undefined
            });
        }
        let singular = lower_pole || upper_pole;
        if singular && exterior {
            return Ok(SetImage::Partial(PartialRange::AtLeast(Decimal::ZERO)));
        }

        let law = Law::new(i, j, &mut cx)?;
        let mut range: Option<Bounds> = if exterior { Some(point(0)?) } else { None };
        let critical = stationary(i, j, &mut cx)?.filter(|(x, _)| {
            left.0.as_bounds().0 <= x.as_bounds().1 && x.as_bounds().0 <= right.0.as_bounds().1
        });
        // Both poles may be present. In that case the minimum at
        // 1/2 is the only finite candidate required for the lower end.
        for (x, y) in [
            (!lower_pole).then_some(left),
            (!upper_pole && lo != hi).then_some(right),
            critical,
        ]
        .into_iter()
        .flatten()
        {
            let s = x.sqrt_with(&mut cx)?;
            let t = y.sqrt_with(&mut cx)?;
            let value = law.beta_density(&s, &t, &mut cx)?;
            range = Some(match range {
                Some(previous) => previous.hull(value),
                None => value,
            });
        }
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let range = range.ok_or(RealError::Unresolved)?.round_with(&mut out)?;
        Ok(if singular {
            SetImage::Partial(PartialRange::AtLeast(range.into_bounds().0))
        } else {
            SetImage::Defined(range)
        })
    }
}
