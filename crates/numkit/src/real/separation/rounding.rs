//! Prove a nonzero grid value or midpoint by separating its difference.

use super::{BinaryOp, Bounds, Height, RealEndpoint, inside};
use crate::{FloatContext, Rounding, Status};

/// Try the grid values and midpoint suggested by the endpoint projections.
/// Both the exact value and candidate lie in `bounds`, so its width bounds
/// their difference. The cached height applies to every candidate.
pub(in crate::real) fn rounding_test<T: RealEndpoint>(
    height: &Height,
    bounds: &Bounds<T>,
    target: &T::Context,
) -> Option<Bounds<T>> {
    if bounds.is_singleton() || bounds.contains_zero() {
        return None;
    }
    let (lo, hi) = bounds.as_bounds();
    // Wait until the interval is local before subtracting endpoints.
    if lo.adjusted().abs_diff(hi.adjusted()) > 1 {
        return None;
    }
    let width = bounds.width_with(&mut T::Context::new(1).ok()?).ok()?;
    if width <= T::ZERO {
        return None;
    }
    let error = Bounds::singleton(width).ok()?;
    let prove = |value: &T| {
        if value.is_zero() || value < lo || value > hi {
            return None;
        }
        let difference = height
            .clone()
            .combine(BinaryOp::Sub, Height::exact(value))?;
        if inside(&error, difference.cut()?) {
            Bounds::singleton(value.clone()).ok()
        } else {
            None
        }
    };
    let rounded = |x: &T, mode| {
        Bounds::singleton(x.clone())
            .ok()?
            .try_round_in(&target.with_rounding(mode))
            .ok()?
    };
    // ZeroFiveUp can skip a grid point on both sides. At powers of
    // the radix those neighbors need not even be equidistant.
    if target.rounding() == Rounding::ZeroFiveUp {
        return prove(&rounded(lo, Rounding::Ceiling)?)
            .or_else(|| prove(&rounded(hi, Rounding::Floor)?));
    }
    let a = rounded(lo, target.rounding())?;
    let b = rounded(hi, target.rounding())?;
    prove(&a).or_else(|| prove(&b)).or_else(|| {
        let precision = lo.precision().max(hi.precision());
        prove(&midpoint(&a, &b, precision)?)
    })
}

/// Compute an exact midpoint in a private context. A zero term can be
/// discarded, including its quantum. Avoid aligning distant exponents.
fn midpoint<T: RealEndpoint>(a: &T, b: &T, precision: usize) -> Option<T> {
    let mut cx = T::Context::new(precision).ok()?;
    let sum = if a.is_zero() {
        b.clone()
    } else if b.is_zero() {
        a.clone()
    } else if a.adjusted().abs_diff(b.adjusted()) <= 1 {
        cx.add(a, b)
    } else {
        return None;
    };
    let value = cx.div(&sum, &T::from(2));
    if !value.is_finite()
        || cx
            .status()
            .intersects(Status::INEXACT | Status::OVERFLOW | Status::INSUFFICIENT_STORAGE)
    {
        return None;
    }
    Some(value)
}

#[cfg(test)]
mod tests {
    use super::midpoint;
    use crate::{Decimal, MAX_EXPONENT, binary::Float, real::RealEndpoint};

    #[test]
    fn distant_exponents_and_inexact_midpoints_are_skipped()
    -> Result<(), Box<dyn std::error::Error>> {
        fn check<T: RealEndpoint + core::fmt::Debug>() -> Result<(), Box<dyn std::error::Error>> {
            let tiny = T::unit(MAX_EXPONENT)?;
            let huge = T::unit(-MAX_EXPONENT)?;
            assert_eq!(midpoint(&tiny, &huge, 8), None);
            assert_eq!(midpoint(&T::ONE, &T::from(2), 1), None);
            assert_eq!(midpoint(&T::ZERO, &T::from(2), 8), Some(T::ONE));
            Ok(())
        }
        check::<Decimal>()?;
        check::<Float>()
    }
}
