//! Observations of one expression. Inspection never starts a new pass.
use super::{Bounds, Evaluator, Real, RealEndpoint, RealError, facts::Fact};
use crate::{ConversionError, FloatContext, IntervalTarget, Rounding};
use core::cmp::Ordering;

impl<T: RealEndpoint> Evaluator<T> {
    /// Inspect the sign without advancing. Zero requires a proof of equality.
    ///
    /// # Errors
    /// Propagates a terminal error from the evaluator.
    pub fn try_sign(&self) -> Result<Option<Ordering>, RealError> {
        self.check()?;
        let Some(b) = self.bounds() else {
            return Ok(None);
        };
        let (lo, hi) = b.as_bounds();
        Ok(if lo > &T::ZERO {
            Some(Ordering::Greater)
        } else if hi < &T::ZERO {
            Some(Ordering::Less)
        } else if b.is_singleton() {
            Some(Ordering::Equal)
        } else {
            None
        })
    }

    /// Test a finite projection without mutating the destination context.
    ///
    /// # Errors
    /// Reports terminal evaluation or destination errors.
    pub fn try_round_with(&self, cx: &T::Context) -> Result<Option<T>, RealError> {
        self.check()?;
        if cx.is_unlimited() {
            return Err(RealError::Limit);
        }
        self.project(|b| b.try_round_in(cx))
    }

    /// Test a direct projection into a fixed or interchange format.
    ///
    /// # Errors
    /// Reports terminal evaluation or destination errors.
    pub fn try_round_to<D: IntervalTarget>(&self, mode: Rounding) -> Result<Option<D>, RealError> {
        self.project(|b| b.clone().try_round_to(mode))
    }

    /// Overflow of the endpoint nearest zero proves a range failure
    /// when the entire enclosure lies on that side of zero.
    fn project<D>(
        &self,
        round: impl Fn(&Bounds<T>) -> Result<Option<D>, ConversionError>,
    ) -> Result<Option<D>, RealError> {
        self.check()?;
        let Some(b) = self.bounds() else {
            return Ok(None);
        };
        match round(b) {
            Err(ConversionError::Range) if !b.is_singleton() => {
                let (lo, hi) = b.as_bounds();
                if !b.contains_zero() {
                    let near = if lo > &T::ZERO { lo } else { hi };
                    round(&Bounds::singleton(near.clone())?)?;
                }
                Ok(None)
            }
            other => Ok(other?),
        }
    }
}

impl<T: RealEndpoint> Real<T> {
    /// Drive the same evaluator available to callers one pass at a time.
    fn decide<D>(
        &self,
        inspect: impl Fn(&Evaluator<T>) -> Result<Option<D>, RealError>,
    ) -> Result<D, RealError> {
        let mut eval = self.evaluator();
        loop {
            eval.step()?;
            if let Some(value) = inspect(&eval)? {
                return Ok(value);
            }
        }
    }

    /// Round once to a fixed scale, Numeric, BID or DPD destination.
    /// A transcendental value on a rounding boundary may never settle.
    ///
    /// # Errors
    /// Reports domain, arithmetic and representation errors.
    pub fn round_to<D: IntervalTarget>(&self, mode: Rounding) -> Result<D, RealError> {
        self.decide(|e| e.try_round_to(mode))
    }

    /// Round to a finite context in the endpoint radix. Flags and traps
    /// remain untouched. Exact boundary cases can require unbounded work.
    ///
    /// # Errors
    /// Rejects exact contexts, overflow and evaluation failures.
    pub fn round_with(&self, cx: &T::Context) -> Result<T, RealError> {
        if cx.is_unlimited() {
            return Err(RealError::Limit);
        }
        self.decide(|e| e.try_round_with(cx))
    }

    /// Establish the sign. General transcendental equality can remain open
    /// indefinitely. Use [Self::evaluator] to pause between passes.
    ///
    /// # Errors
    /// Propagates domain, arithmetic and representation errors.
    pub fn sign(&self) -> Result<Ordering, RealError> {
        match self.fact {
            Fact::Positive => Ok(Ordering::Greater),
            Fact::Negative => Ok(Ordering::Less),
            Fact::Zero => Ok(Ordering::Equal),
            Fact::Unknown | Fact::Defined => self.decide(Evaluator::try_sign),
        }
    }

    /// Compare exact points. Like [Self::sign], this may refine indefinitely.
    ///
    /// # Errors
    /// Propagates domain, arithmetic and representation errors.
    pub fn compare(&self, rhs: &Self) -> Result<Ordering, RealError> {
        (self - rhs).sign()
    }
}
