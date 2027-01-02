//! Incomplete Legendre integrals on the scalar kernels' bounded window.

use alloc::borrow::Cow;

use super::checked;
use crate::{
    Context, Decimal, Rounding,
    real::{Bounds, RealError, RealSet, SetImage},
};

/// Project a nonempty measurement outward. Since ±1 are exactly
/// representable, this tests the work window without clipping inputs.
fn coordinate<'a>(x: &'a RealSet, work: &mut Context) -> Result<Cow<'a, Bounds>, RealError> {
    let value = match x {
        RealSet::Empty => return Err(RealError::Domain),
        RealSet::Interval(i) => Cow::Borrowed(i),
        RealSet::Ball(b) if b.is_singleton() => Cow::Owned(Bounds::singleton(b.center().clone())?),
        RealSet::Ball(b) => {
            if b.center().abs() > Decimal::ONE || *b.radius() > Decimal::ONE {
                return Err(RealError::Limit);
            }
            let (mut lo, mut hi) = b.interval_with(work)?.into_bounds();
            // At exact contact, use the sign on the nonzero side of
            // the measurement instead of the subtraction's zero sign.
            if b.center().abs() == *b.radius() {
                if lo.is_zero() {
                    lo = Decimal::ZERO;
                } else if hi.is_zero() {
                    hi = -Decimal::ZERO;
                }
            }
            Cow::Owned(Bounds::new(lo, hi)?)
        }
    };
    let (lo, hi) = value.as_bounds();
    if *lo < -Decimal::ONE || *hi > Decimal::ONE {
        return Err(RealError::Limit);
    }
    Ok(value)
}

/// Choose one endpoint of a measured coordinate.
const fn end(x: &Bounds, high: bool) -> &Decimal {
    let (lo, hi) = x.as_bounds();
    if high { hi } else { lo }
}

/// At positive amplitude F and Π increase in m, E decreases in m,
/// and Π increases in n. At negative amplitude reverse each choice.
fn point(
    phi: &Decimal,
    m: &Bounds,
    n: Option<&Bounds>,
    second: bool,
    upper: bool,
    out: Context,
) -> Result<Decimal, RealError> {
    let mut cx = out.with_rounding(if upper {
        Rounding::Ceiling
    } else {
        Rounding::Floor
    });
    // All three integrands are positive and bounded by 8 in the
    // supported box. In this regime both the amplitude and integral
    // lie strictly between zero and the first subnormal in magnitude.
    if phi.is_zero() || phi.adjusted() < cx.etiny() - 1 {
        return checked(cx.round(phi), cx);
    }
    let high = upper != phi.is_sign_negative();
    let parameter = end(m, high != second);
    let y = if let Some(n) = n {
        cx.elliptic_pi_inc(end(n, high), phi, parameter)
    } else if second {
        cx.elliptic_e_inc(phi, parameter)
    } else {
        cx.elliptic_f(phi, parameter)
    };
    checked(y, cx)
}

/// Every integrand is positive, so the amplitude selects the two
/// extremizing faces even when the measurement crosses zero.
fn image(
    phi: &RealSet,
    m: &RealSet,
    n: Option<&RealSet>,
    second: bool,
    precision: usize,
) -> Result<SetImage, RealError> {
    if !(1..=96).contains(&precision) {
        return Err(RealError::Limit);
    }
    if matches!(phi, RealSet::Empty)
        || matches!(m, RealSet::Empty)
        || matches!(n, Some(RealSet::Empty))
    {
        return Ok(SetImage::Empty);
    }
    let out = Context::new(precision).map_err(|_| RealError::Limit)?;
    let work = &mut Context::new(precision + 24).map_err(|_| RealError::Limit)?;
    let phi = coordinate(phi, work)?;
    let m = coordinate(m, work)?;
    let n = n.map(|x| coordinate(x, work)).transpose()?;
    let (a, b) = phi.as_bounds();
    let lo = point(a, &m, n.as_deref(), second, false, out)?;
    let hi = point(b, &m, n.as_deref(), second, true, out)?;
    Ok(SetImage::Defined(Bounds::new(lo, hi)?))
}

impl RealSet {
    /// Enclose Legendre's incomplete first-kind integral F(φ|m) for
    /// independent measurements of amplitude `self` in radians and
    /// parameter `m`. At m = 0 this integral equals the amplitude.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let angles = Bounds::new(-Decimal::ONE, Decimal::ONE)?;
    /// let phi = RealSet::from(angles.clone());
    /// let zero = RealSet::from(Bounds::singleton(Decimal::ZERO)?);
    /// assert_eq!(phi.elliptic_f_at(&zero, 8)?, SetImage::Defined(angles));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires 1 through 96 output digits and |φ|, |m| ≤ 1. Unsupported
    /// work or a scalar rounding refusal gives [`RealError::Limit`].
    /// Arithmetic errors propagate.
    pub fn elliptic_f_at(&self, m: &Self, precision: usize) -> Result<SetImage, RealError> {
        image(self, m, None, false, precision)
    }

    /// Enclose Legendre's incomplete second-kind integral E(φ|m) for
    /// independent amplitude `self` in radians and parameter `m`.
    ///
    /// # Errors
    ///
    /// The limits of [`Self::elliptic_f_at`] apply.
    pub fn elliptic_e_inc_at(&self, m: &Self, precision: usize) -> Result<SetImage, RealError> {
        image(self, m, None, true, precision)
    }

    /// Enclose Legendre's incomplete third-kind integral Π(n;φ|m) for
    /// independent measurements of characteristic `self`, amplitude
    /// `phi` in radians and parameter `m`.
    ///
    /// # Errors
    ///
    /// The limits of [`Self::elliptic_f_at`] apply. The characteristic
    /// also requires |n| ≤ 1.
    pub fn elliptic_pi_inc_at(
        &self,
        phi: &Self,
        m: &Self,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        image(phi, m, Some(self), false, precision)
    }
}
