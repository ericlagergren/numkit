//! Complete third kind Π(n|m) on the Cartesian product of two measurements.

use alloc::borrow::Cow;

use super::{checked, project};
use crate::{
    Context, Decimal, Rounding,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// A nonempty coordinate with at least one value strictly below one.
struct Window<'a> {
    /// Outward lower endpoint, always below one.
    lo: Cow<'a, Decimal>,
    /// Outward upper endpoint, possibly reaching one by rounding alone.
    hi: Cow<'a, Decimal>,
    /// Exact membership of one in the original measurement.
    pole: bool,
}

/// Preserve exact endpoints when available. Since one is representable,
/// a rounded lower endpoint is below one iff the exact one is.
fn window(x: &RealSet, p: usize) -> Result<Option<Window<'_>>, RealError> {
    let (lo, hi, pole) = match x {
        RealSet::Empty => return Ok(None),
        RealSet::Interval(i) => {
            let (lo, hi) = i.as_bounds();
            (
                Cow::Borrowed(lo),
                Cow::Borrowed(hi),
                i.contains(Decimal::ONE),
            )
        }
        RealSet::Ball(b) => {
            let pole = b.contains(&Decimal::ONE);
            if !pole && *b.center() > Decimal::ONE {
                return Ok(None);
            }
            if b.is_singleton() {
                (Cow::Borrowed(b.center()), Cow::Borrowed(b.center()), pole)
            } else {
                let (lo, hi) = project(b, pole, p)?;
                (Cow::Owned(lo), Cow::Owned(hi), pole)
            }
        }
    };
    Ok((*lo < Decimal::ONE).then_some(Window { lo, hi, pole }))
}

impl RealSet {
    /// Enclose the ordinary complete elliptic integral Π(n|m). The
    /// characteristic `self` and the parameter `m` vary independently,
    /// even when they refer to the same measurement. Both must be < 1.
    /// Approaching one in either coordinate gives a partial upper ray
    /// if the other coordinate has any valid values.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, PartialRange, RealSet, SetImage};
    /// let n = RealSet::from(Bounds::new(Decimal::new(75, 2), Decimal::ONE)?);
    /// let m = RealSet::from(Bounds::singleton(Decimal::ZERO)?);
    /// let lo = Decimal::new(31415, 4);
    /// assert_eq!(n.elliptic_pi_at(&m, 5)?, SetImage::Partial(PartialRange::AtLeast(lo)));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires 1 through 512 output digits. Unsupported work or scalar
    /// refusal returns [`RealError::Limit`]. If projection alone introduces
    /// a pole at 8192 digits and a finite upper value is required, returns
    /// [`RealError::Unresolved`]. Arithmetic errors propagate.
    pub fn elliptic_pi_at(&self, m: &Self, precision: usize) -> Result<SetImage, RealError> {
        if !(1..=512).contains(&precision) {
            return Err(RealError::Limit);
        }
        if matches!(self, Self::Empty) || matches!(m, Self::Empty) {
            return Ok(SetImage::Empty);
        }
        // Either empty intersection settles the product, even if
        // projecting the other measurement would exceed the work limit.
        let (n, m) = match (window(self, precision), window(m, precision)) {
            (Ok(None), _) | (_, Ok(None)) => return Ok(SetImage::Undefined),
            (Err(e), _) | (_, Err(e)) => return Err(e),
            (Ok(Some(n)), Ok(Some(m))) => (n, m),
        };
        let pole = n.pole || m.pole;
        if !pole && (*n.hi >= Decimal::ONE || *m.hi >= Decimal::ONE) {
            return Err(RealError::Unresolved);
        }
        let out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let mut down = out.with_rounding(Rounding::Floor);
        let lo = checked(down.elliptic_pi(&*n.lo, &*m.lo), down)?;
        if pole {
            return Ok(SetImage::Partial(PartialRange::AtLeast(lo)));
        }
        let mut up = out.with_rounding(Rounding::Ceiling);
        let hi = checked(up.elliptic_pi(&*n.hi, &*m.hi), up)?;
        Ok(SetImage::Defined(Bounds::new(lo, hi)?))
    }
}
