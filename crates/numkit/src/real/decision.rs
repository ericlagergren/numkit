//! Certify a decision on unformatted outward bounds.
use alloc::rc::Rc;
use core::cmp::Ordering;

use crate::{
    ConversionError, Decimal, IntervalTarget, Rounding,
    real::{BinaryOp, Bounds, Evaluation, Limits, Node, Real, RealEndpoint, RealError, Stop},
};

/// A decision with the closed interval that established it.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct Certified<T, F = Decimal> {
    /// The common rounded value or proven ordering.
    pub value: T,
    /// Bounds on the expression, or on the difference for a comparison.
    pub bounds: Bounds<F>,
}

/// A decision attempt, including the last enclosure and work counters
/// even when the requested decision could not be proved.
#[derive(Debug)]
#[must_use]
pub struct Decision<T, F = Decimal> {
    /// Present only on [`Stop::Satisfied`].
    pub value: Option<T>,
    /// Inspect the stopping reason before increasing the budget.
    pub evaluation: Evaluation<F>,
}

impl<T, F: RealEndpoint> Decision<T, F> {
    /// Keep the certificate on success and map exhausted budgets to an error.
    ///
    /// # Errors
    ///
    /// Propagates evaluation errors. Unresolved rounding or ordering never
    /// yields a guessed value.
    pub fn result(self) -> Result<Certified<T, F>, RealError> {
        let bounds = self.evaluation.result()?;
        let value = self.value.ok_or(RealError::Unresolved)?;
        Ok(Certified { value, bounds })
    }
}

impl<F: RealEndpoint> Node<F> {
    /// Stop as soon as the raw enclosure proves a single answer.
    fn decide<T>(
        &self,
        limits: Limits,
        mut test: impl FnMut(&Bounds<F>) -> Result<Option<T>, RealError>,
    ) -> Decision<T, F> {
        let mut value = None;
        let evaluation = self.refine(limits, |bounds| {
            value = test(bounds)?;
            Ok(value.is_some())
        });
        if evaluation.stop != Stop::Satisfied {
            value = None;
        }
        Decision { value, evaluation }
    }

    /// Refine until the bounds determine the sign.
    fn decide_sign(&self, limits: Limits) -> Decision<Ordering, F> {
        self.decide(limits, |x| {
            let (lo, hi) = x.as_bounds();
            Ok(if lo > &F::ZERO {
                Some(Ordering::Greater)
            } else if hi < &F::ZERO {
                Some(Ordering::Less)
            } else if x.is_singleton() {
                Some(Ordering::Equal)
            } else {
                None
            })
        })
    }
}

impl<F: RealEndpoint> Real<F> {
    /// Round directly to a compile-time fixed scale, Numeric, BID or DPD
    /// destination. The limit counts significant digits of working precision.
    ///
    /// Agreement proves the numerical result and zero sign. The lower
    /// endpoint supplies its quantum. It does not prove exactness or flags.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Unresolved`] if the endpoints still disagree
    /// at the limit. See [`Self::decide_round_to`] for diagnostics and
    /// [`Self::enclose_with_limit`] for evaluation errors.
    ///
    /// ```
    /// use numkit::{Fixed64, Rational, Rounding};
    /// use numkit::real::DecimalReal;
    /// type Cents = Fixed64<2>;
    /// let rate = DecimalReal::from(Rational::new(1, 20)?);
    /// let balance = DecimalReal::from(100) * rate.exp();
    /// let answer = balance.round_to::<Cents>(Rounding::HalfEven, 128)?;
    /// assert_eq!(answer.value.raw(), 10513);
    /// assert_eq!(answer.bounds.try_round_to::<Cents>(Rounding::HalfEven)?, Some(answer.value));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn round_to<D: IntervalTarget>(
        &self,
        mode: Rounding,
        limit: usize,
    ) -> Result<Certified<D, F>, RealError> {
        self.decide_round_to(mode, Limits::new(limit)).result()
    }

    /// Like [`Self::round_to`], retaining diagnostics on success and failure.
    /// An endpoint outside the destination can move inside on refinement.
    /// A singleton outside the destination gives an arithmetic error, even
    /// when directed overflow would saturate at a finite value.
    pub fn decide_round_to<D: IntervalTarget>(
        &self,
        mode: Rounding,
        limits: Limits,
    ) -> Decision<D, F> {
        self.node
            .decide(limits, |x| rounding(x, x.clone().try_round_to(mode)))
    }

    /// Certify a finite result in the endpoint radix. The context
    /// supplies precision, rounding and exponent limits independently of
    /// the evaluation budget. Its status and traps remain untouched.
    /// The lower endpoint supplies the output quantum. For arithmetic and
    /// square roots over rational or exact endpoint inputs, a separation
    /// proof may narrow the result to a nonzero grid point or midpoint.
    ///
    /// # Errors
    ///
    /// See [`Self::round_to`]. Agreement does not imply exactness or prove
    /// any final status flags.
    pub fn round_with(
        &self,
        target: &F::Context,
        limit: usize,
    ) -> Result<Certified<F, F>, RealError> {
        self.decide_round_with(target, Limits::new(limit)).result()
    }

    /// Like [`Self::round_with`], retaining the last bounds and work report.
    pub fn decide_round_with(&self, target: &F::Context, limits: Limits) -> Decision<F, F> {
        let mut prove = super::separation::rounding_test(&self.node, target);
        let mut witness = None;
        let mut decision = self.node.decide(limits, |x| {
            let ordinary = x.try_round_in(target);
            if let Ok(None) = ordinary
                && let Some(point) = prove(x)
                && let Ok(Some(value)) = point.try_round_in(target)
            {
                witness = Some(point);
                return Ok(Some(value));
            }
            rounding(x, ordinary)
        });
        if decision.value.is_some() && witness.is_some() {
            decision.evaluation.bounds = witness;
        }
        decision
    }

    /// Compare the expression with zero. Either sign of zero is equal.
    ///
    /// # Errors
    ///
    /// An enclosure touching zero cannot establish a strict sign.
    /// Returns [`RealError::Unresolved`] on precision exhaustion.
    pub fn sign(&self, limit: usize) -> Result<Certified<Ordering, F>, RealError> {
        self.decide_sign(Limits::new(limit)).result()
    }

    /// Like [`Self::sign`], retaining the last bounds and work report.
    pub fn decide_sign(&self, limits: Limits) -> Decision<Ordering, F> {
        self.node.decide_sign(limits)
    }

    /// Compare two expressions. The deciding bounds enclose `self - rhs`.
    ///
    /// # Errors
    ///
    /// Domain and precision failures propagate. Equality of independently
    /// built expressions can remain unresolved at every precision.
    pub fn compare(&self, rhs: &Self, limit: usize) -> Result<Certified<Ordering, F>, RealError> {
        self.decide_compare(rhs, Limits::new(limit)).result()
    }

    /// Like [`Self::compare`], retaining diagnostics even for an undecided order.
    pub fn decide_compare(&self, rhs: &Self, limits: Limits) -> Decision<Ordering, F> {
        if !Rc::ptr_eq(&self.node, &rhs.node) {
            // Evaluate a temporary root. Both operands may use all 256
            // levels. The subtraction still shares the cache and budget.
            return Node::Combine(BinaryOp::Sub, self.clone(), rhs.clone()).decide_sign(limits);
        }
        // Identity proves equality only after establishing that the common
        // expression is defined. Report the exact difference in that case.
        let mut decision = self.node.decide(limits, |_| Ok(Some(Ordering::Equal)));
        decision.evaluation.bounds = decision.value.and_then(|_| Bounds::singleton(F::ZERO).ok());
        decision
    }
}

/// Only the true value needs to fit. A provisional bound can overflow
/// even when the exact answer is representable.
fn rounding<T, F: RealEndpoint>(
    bounds: &Bounds<F>,
    result: Result<Option<T>, ConversionError>,
) -> Result<Option<T>, RealError> {
    match result {
        Err(ConversionError::Range) if !bounds.is_singleton() => Ok(None),
        other => Ok(other?),
    }
}
