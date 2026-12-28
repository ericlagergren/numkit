//! Measured distributions supported on the nonnegative half-line.

use crate::{
    Context, ConversionError, Decimal, Rounding, Status,
    real::{Bounds, RealError, RealSet},
};

mod lognormal;
mod quantiles;
mod weibull;

/// The probability at a negative argument is the probability at zero.
/// Discard negative extent before rounding, because an irrelevant left
/// endpoint can overflow even when the positive extent is small.
fn nonnegative(input: &RealSet, cx: &mut Context) -> Result<Option<Bounds>, RealError> {
    let zero = Decimal::ZERO;
    let result = match input {
        RealSet::Empty => return Ok(None),
        RealSet::Interval(x) => {
            let (lo, hi) = x.as_bounds();
            if *hi <= zero {
                Bounds::singleton(zero)?
            } else if *lo < zero {
                Bounds::new(zero, hi.clone())?
            } else {
                x.clone()
            }
        }
        RealSet::Ball(b) if b.center() < b.radius() => {
            if !b.contains(&zero) {
                return Ok(Some(Bounds::singleton(zero)?));
            }
            let mut up = cx.with_rounding(Rounding::Ceiling);
            let hi = up.add(b.center(), b.radius());
            let failed = Status::OVERFLOW | Status::INSUFFICIENT_STORAGE;
            if !hi.is_finite() || up.status().intersects(failed) {
                return Err(RealError::Arithmetic(ConversionError::Range));
            }
            Bounds::new(zero, hi)?
        }
        RealSet::Ball(b) => b.interval_with(cx)?,
    };
    Ok(Some(result))
}
