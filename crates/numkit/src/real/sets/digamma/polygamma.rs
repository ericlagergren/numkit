//! Measured positive-order derivatives on the positive real axis.

use crate::{
    Context, Decimal, Rounding, Status,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// The scalar method uses a directed Euler–Maclaurin enclosure with
/// agreement checks. A subnormal or signed zero may be an outward bound.
fn endpoint(n: u32, x: &Decimal, mut cx: Context) -> Result<Decimal, RealError> {
    let y = cx.polygamma(n, x);
    if !y.is_finite() || cx.status().contains(Status::OVERFLOW) {
        return Err(RealError::Limit);
    }
    Ok(y)
}

/// At order n ≥ 1 the magnitude is n! times the strictly decreasing
/// sum of (x+j)^−(n+1). Even orders have a minus sign. The upper
/// argument supplies the finite end of either one-sided ray.
fn image(n: u32, lo: &Decimal, hi: &Decimal, out: Context) -> Result<SetImage, RealError> {
    if *hi <= Decimal::ZERO {
        return Ok(SetImage::Undefined);
    }
    let down = out.with_rounding(Rounding::Floor);
    let up = out.with_rounding(Rounding::Ceiling);
    let increasing = n.is_multiple_of(2);
    let far = endpoint(n, hi, if increasing { up } else { down })?;
    if *lo <= Decimal::ZERO {
        return Ok(SetImage::Partial(if increasing {
            PartialRange::AtMost(far)
        } else {
            PartialRange::AtLeast(far)
        }));
    }
    let near = endpoint(n, lo, if increasing { down } else { up })?;
    let (a, b) = if increasing { (near, far) } else { (far, near) };
    Ok(SetImage::Defined(Bounds::new(a, b)?))
}

impl RealSet {
    /// Enclose trigamma ψ′ on the positive part of this measurement.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::polygamma_at`] of order 1.
    pub fn trigamma_at(&self, precision: usize) -> Result<SetImage, RealError> {
        self.polygamma_at(1, precision)
    }

    /// Enclose the derivative of order n of ψ. Order zero delegates
    /// to [`Self::digamma_at`]. Positive orders use the restriction x > 0
    /// of [`Context::polygamma`], excluding even negative nonintegers
    /// where the derivative exists. Contact with zero and some positive
    /// inputs gives an upper ray at odd orders and a lower ray at even
    /// orders. Nonempty measurements with no positive point give
    /// [`SetImage::Undefined`] for all positive orders.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, PartialRange, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::ONE)?);
    /// let lo = Decimal::new(16449, 4);
    /// assert_eq!(x.trigamma_at(5)?, SetImage::Partial(PartialRange::AtLeast(lo)));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires n ≤ 32 and a positive precision. Unsupported
    /// work, scalar failure, overflow or a ball projection that loses
    /// a positive endpoint give [`RealError::Limit`]. Order zero inherits
    /// the domain, work limits and errors of [`Self::digamma_at`].
    pub fn polygamma_at(&self, n: u32, precision: usize) -> Result<SetImage, RealError> {
        if n == 0 {
            return self.digamma_at(precision);
        }
        if n > 32 || !(1..=Context::MAX_PRECISION).contains(&precision) {
            return Err(RealError::Limit);
        }
        let out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let b = match self {
            Self::Empty => return Ok(SetImage::Empty),
            Self::Interval(i) => {
                let (lo, hi) = i.as_bounds();
                return image(n, lo, hi, out);
            }
            Self::Ball(b) if b.is_singleton() => return image(n, b.center(), b.center(), out),
            Self::Ball(b) => b,
        };
        let (c, r) = (b.center(), b.radius());
        if *c <= -r {
            return Ok(SetImage::Undefined);
        }
        let work = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
        let hi = work.with_rounding(Rounding::Ceiling).add(c, r);
        if !hi.is_finite() || hi <= Decimal::ZERO {
            return Err(RealError::Limit);
        }
        // A projected zero must never introduce a spurious pole.
        if c <= r {
            return image(n, &Decimal::ZERO, &hi, out);
        }
        let lo = work.with_rounding(Rounding::Floor).sub(c, r);
        if !lo.is_finite() || lo <= Decimal::ZERO {
            return Err(RealError::Limit);
        }
        image(n, &lo, &hi, out)
    }
}
