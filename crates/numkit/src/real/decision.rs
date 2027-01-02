//! Observations of one expression. Inspection never starts a new pass.
use core::cmp::Ordering;

use super::{
    BinaryOp, Bounds, Evaluator, Node, Real, RealEndpoint, RealError, UnaryOp, facts::Fact,
};
use crate::{ConversionError, Decimal, FloatContext, IntervalTarget, Rounding};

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
        } else if self.positive() {
            Some(Ordering::Greater)
        } else {
            match self.point.fact {
                Fact::Negative => Some(Ordering::Less),
                Fact::Zero => Some(Ordering::Equal),
                _ => None,
            }
        })
    }

    /// Once a power has a bound, strict positivity follows from its domain.
    fn positive(&self) -> bool {
        self.point.fact == Fact::Positive
            || matches!(self.point.node.as_ref(), Node::Combine(BinaryOp::Pow, ..))
    }

    /// Test a finite projection without mutating the destination context.
    /// Algebraic separation can settle a nonzero grid point or midpoint
    /// even when the current enclosure straddles it.
    ///
    /// # Errors
    /// Reports terminal evaluation or destination errors.
    pub fn try_round_with(&self, cx: &T::Context) -> Result<Option<T>, RealError> {
        self.check()?;
        if cx.is_unlimited() {
            return Err(RealError::Limit);
        }
        let ordinary = self.project(
            cx.precision() as i64 - cx.exponents().0 + 2,
            cx.precision(),
            |b| b.try_round_in(cx),
        )?;
        if ordinary.is_some() {
            return Ok(ordinary);
        }
        let Some(point) = self
            .height()
            .zip(self.bounds())
            .and_then(|(height, bounds)| super::separation::rounding_test(height, bounds, cx))
        else {
            return Ok(None);
        };
        Ok(point.try_round_in(cx)?)
    }

    /// Test a direct projection into a fixed or interchange format.
    ///
    /// # Errors
    /// Reports terminal evaluation or destination errors.
    pub fn try_round_to<D: IntervalTarget>(&self, mode: Rounding) -> Result<Option<D>, RealError> {
        // Four binary fractional places cover one decimal place.
        let places = 4 * crate::interval::rounding_proxy_scale::<D>();
        let cutoff = T::unit(places)?;
        let negative_cutoff = -cutoff.clone();
        self.project(places, 256, |b| {
            let (lo, hi) = b.as_bounds();
            let is_tiny = |x: &T| !x.is_zero() && x >= &negative_cutoff && x <= &cutoff;
            if !is_tiny(lo) && !is_tiny(hi) {
                return b.clone().try_round_to(mode);
            }
            let decimal = |x: &T| -> Result<Decimal, ConversionError> {
                if is_tiny(x) {
                    // Each mode is constant on either open half-cell next
                    // to zero. Keep the replacement at or below the cutoff
                    // in magnitude so it stays ordered against a larger endpoint.
                    Ok(Decimal::new(
                        if x.is_sign_negative() { -1 } else { 1 },
                        places as i32,
                    ))
                } else {
                    Ok(x.try_as_decimal()?.into_owned())
                }
            };
            Bounds::new(decimal(lo)?, decimal(hi)?)?.try_round_to(mode)
        })
    }

    /// Overflow of the endpoint nearest zero proves a range failure
    /// when the entire enclosure lies on that side of zero.
    fn project<D>(
        &self,
        tiny: i64,
        digits: usize,
        round: impl Fn(&Bounds<T>) -> Result<Option<D>, ConversionError>,
    ) -> Result<Option<D>, RealError> {
        self.check()?;
        let Some(b) = self.bounds() else {
            return Ok(None);
        };
        if b.is_singleton() {
            return Ok(round(b)?);
        }
        // Project the one-sided limit at a proved open endpoint. The
        // surrogate is closer than half the nearest target spacing and
        // is used only for rounding, never as a new enclosure.
        let (mut lo, mut hi) = b.clone().into_bounds();
        if lo.is_zero() {
            lo = if self.positive() {
                T::unit(tiny)?
            } else {
                T::ZERO
            };
            if lo > hi {
                lo = hi.clone();
            }
        }
        if hi.is_zero() {
            hi = if self.point.fact == Fact::Negative {
                -T::unit(tiny)?
            } else {
                T::ZERO
            };
            if hi < lo {
                hi = lo.clone();
            }
        }
        if matches!(
            &*self.point.node,
            Node::Apply(
                UnaryOp::Tanh | UnaryOp::Erf | UnaryOp::NormalCdf | UnaryOp::NormalSf,
                _
            )
        ) && (hi == T::ONE || lo == -T::ONE)
        {
            let p = digits + 3;
            let mut work = T::Context::new(p).map_err(|_| RealError::Limit)?;
            let inner = work.sub(&T::ONE, &T::unit(p as i64)?);
            if hi == T::ONE && inner > lo {
                hi = inner.clone();
            } else if hi == T::ONE {
                hi = lo.clone();
            }
            if lo == -T::ONE {
                lo = if -inner.clone() < hi {
                    -inner
                } else {
                    hi.clone()
                };
            }
        }
        let adjusted = Bounds::new(lo, hi)?;
        let b = &adjusted;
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
    /// Exact rounding boundaries can require unbounded refinement. Use
    /// [Evaluator::try_round_to] to inspect the current proof state.
    ///
    /// # Errors
    /// Reports domain, arithmetic and representation errors.
    pub fn round_to<D: IntervalTarget>(&self, mode: Rounding) -> Result<D, RealError> {
        self.decide(|e| e.try_round_to(mode))
    }

    /// Round to a finite context in the endpoint radix. Flags and traps
    /// remain untouched. Exact rounding boundaries can require unbounded
    /// refinement. Use [Evaluator::try_round_with] to inspect the current
    /// proof state.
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
    /// For a single pass, use [Self::bounds_with] on the difference.
    ///
    /// # Errors
    /// Propagates domain, arithmetic and representation errors.
    pub fn compare(&self, rhs: &Self) -> Result<Ordering, RealError> {
        (self - rhs).sign()
    }
}
