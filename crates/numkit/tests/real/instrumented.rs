//! White-box regressions. Compile inside the library so only test builds
//! expose diagnostic counters. Relative error is a property checked by
//! this independent test harness.
use numkit::{
    ConversionError, Decimal, FloatContext, Rounding,
    real::{Bounds, RealEndpoint, RealError},
};

mod adaptive;
mod atan2;
mod binary;
mod bounds;
mod decision;
mod domains;
mod erf;
mod functions;
mod hyperbolic;
mod inverse_hyperbolic;
mod log_sum;
mod normal;
mod normal_inverse;
mod powers;
mod quarter_turns;
mod rational_power;
mod reductions;
mod resumption;
mod review_regressions;
mod root_difference;
mod separation;
mod shifted;

/// A bound on the full width of an enclosure, with finite nonnegative
/// tolerances. Two zero tolerances request an exact singleton.
#[derive(Debug, Clone, PartialEq)]
struct Goal<T = Decimal> {
    /// Largest width accepted on its own, whatever the value.
    absolute: T,
    /// Largest width as a fraction of the value's magnitude.
    relative: T,
}

impl<T: RealEndpoint> Goal<T> {
    /// Require width at most `tolerance`.
    const fn absolute(tolerance: T) -> Self {
        Self::mixed(tolerance, T::ZERO)
    }

    /// Require width at most `tolerance` times the least possible magnitude.
    /// An enclosure containing zero must therefore be a singleton.
    const fn relative(tolerance: T) -> Self {
        Self::mixed(T::ZERO, tolerance)
    }

    /// Require width at most `absolute + relative * min_abs(bounds)`.
    const fn mixed(absolute: T, relative: T) -> Self {
        Self { absolute, relative }
    }

    /// Whether `bounds` is narrow enough. Rounding can only reject it.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite or negative tolerances and arithmetic failures.
    fn satisfied(&self, bounds: &Bounds<T>, cx: &mut T::Context) -> Result<bool, RealError> {
        for t in [&self.absolute, &self.relative] {
            if !t.is_finite() || t < &T::ZERO {
                return Err(RealError::Arithmetic(ConversionError::Invalid));
            }
        }
        if bounds.is_singleton() {
            return Ok(true);
        }
        let width = bounds.width_with(cx)?;
        if self.relative.is_zero() || bounds.contains_zero() {
            return Ok(width <= self.absolute);
        }
        // For positive bounds the lower endpoint is nearest zero. For
        // negative bounds the upper endpoint is nearest. Both terms of the
        // allowance are nonnegative, so rounding down twice is sufficient.
        let (lo, hi) = bounds.as_bounds();
        let least = if lo.is_sign_negative() {
            hi.try_abs()?
        } else {
            lo.clone()
        };
        let mut down = cx.with_rounding(Rounding::Floor);
        let scaled = down.mul(&self.relative, &least);
        let allowance = down.add(&self.absolute, &scaled);
        if !allowance.is_finite() {
            return Err(RealError::Arithmetic(ConversionError::Range));
        }
        Ok(width <= allowance)
    }
}

/// Exercise caller-controlled precision and independently check the requested width.
trait Probe<F: numkit::real::RealEndpoint> {
    fn at_width(
        &self,
        digits: usize,
        p: usize,
    ) -> Result<numkit::real::Bounds<F>, numkit::real::RealError>;
    fn at_accuracy(
        &self,
        goal: Goal<F>,
        p: usize,
    ) -> Result<numkit::real::Bounds<F>, numkit::real::RealError>;
}
impl<F: numkit::real::RealEndpoint> Probe<F> for numkit::real::Real<F> {
    fn at_width(
        &self,
        digits: usize,
        p: usize,
    ) -> Result<numkit::real::Bounds<F>, numkit::real::RealError> {
        self.at_accuracy(Goal::absolute(F::unit(digits as i64)?), p)
    }
    fn at_accuracy(
        &self,
        goal: Goal<F>,
        p: usize,
    ) -> Result<numkit::real::Bounds<F>, numkit::real::RealError> {
        use numkit::{FloatContext, real::RealError};
        let mut cx = F::Context::new(p).map_err(|_| RealError::Limit)?;
        let mut e = self.evaluator();
        loop {
            let n = e.progress().precision;
            if n == p {
                return Err(RealError::Unresolved);
            }
            let next = if n == 0 { 16 } else { n * 2 };
            if next >= p {
                e.refine_with(&cx)?;
            } else {
                e.step()?;
            }
            if let Some(b) = e.bounds()
                && goal.satisfied(b, &mut cx)?
            {
                return Ok(b.clone());
            }
        }
    }
}
