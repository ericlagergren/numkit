//! Prove a nonzero grid value or midpoint by separating its difference.

use super::{BinaryOp, Bounds, Height, Node, RealEndpoint, estimate, inside};
use crate::{FloatContext, Rounding, Status};

/// Called only on disagreement of the finite rounded endpoints. Cache
/// the height and degree once for all candidates and precision passes.
pub(in crate::real) fn rounding_test<'a, T: RealEndpoint>(
    root: &'a Node<T>,
    target: &'a T::Context,
) -> impl FnMut(&Bounds<T>) -> Option<Bounds<T>> + 'a {
    let mut metadata = None;
    move |bounds| {
        if bounds.is_singleton() || bounds.contains_zero() {
            return None;
        }
        let (lo, hi) = bounds.as_bounds();
        // Wait until the interval is local before subtracting endpoints.
        if lo.adjusted().abs_diff(hi.adjusted()) > 1 {
            return None;
        }
        let (degree, height) = (*metadata.get_or_insert_with(|| estimate(root)))?;
        let width = bounds.width_with(&mut T::Context::new(1).ok()?).ok()?;
        if width <= T::ZERO {
            return None;
        }
        let error = Bounds::singleton(width).ok()?;
        let prove = |value: &T| {
            if value.is_zero() || value < lo || value > hi {
                return None;
            }
            // The candidate is rational, so adjoining it leaves the
            // degree bound unchanged. Both points lie in this interval.
            let difference = height.combine(BinaryOp::Sub, Height::exact(value)?)?;
            if inside(&error, difference.exponent(degree)?) {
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
