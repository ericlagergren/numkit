//! Equally spaced cash flows, starting at time zero.

pub(crate) mod bond;

use crate::{
    Context, ConversionError, Decimal, DecimalOperand, DecimalPolynomialRoot, RootBracket, Status,
};

/// Refuse an excessive dense shift before aligning the rate with one.
const MAX_DIGITS: usize = 100_000;

/// Reject approximate intermediates even when the rounded value is finite.
fn exact(cx: &Context, x: Decimal) -> Result<Decimal, ConversionError> {
    if x.is_finite()
        && !cx
            .status()
            .intersects(Status::INEXACT | Status::INSUFFICIENT_STORAGE | Status::OVERFLOW)
    {
        Ok(x)
    } else {
        Err(ConversionError::Range)
    }
}

/// Form the positive growth factor without rounding away any rate digits.
fn growth(rate: &Decimal) -> Result<Decimal, ConversionError> {
    if !rate.is_finite() {
        return Err(ConversionError::NonFinite);
    }
    if *rate <= -Decimal::ONE {
        return Err(ConversionError::Invalid);
    }
    if rate.is_zero() {
        return Ok(Decimal::ONE);
    }
    if rate.adjusted().max(0) - rate.exp.min(0) >= MAX_DIGITS as i64 {
        return Err(ConversionError::Range);
    }
    let mut cx = Context::UNLIMITED;
    let q = cx.add(&Decimal::ONE, rate);
    let q = cx.reduce(&q);
    exact(&cx, q)
}

impl Context {
    /// Net present value of equally spaced payments at a rate per period.
    /// The first flow is due immediately. Positive amounts are receipts.
    /// Round the exact sum of flows indexed by t divided by (1 + rate)^t
    /// once, in the caller's mode. A zero rate gives the undiscounted sum.
    ///
    /// Empty schedules, infinities and rates ≤ −1 signal invalid operation.
    /// NaNs propagate. Aligning the rate with one and the bound on the
    /// denominator coefficient (period count times reduced growth factor
    /// digits) each allow 100,000 digits. Zero rates and single payments skip both limits.
    /// Excessive work or exhaustion of exact decimal arithmetic signals
    /// insufficient storage. An exact context rejects a repeating result.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let flows = [-100, 55, 66].map(Decimal::from);
    /// let mut cx = Context::new(8)?;
    /// let pv = cx.npv(&Decimal::new(1, 1), &flows);
    /// assert_eq!(pv.to_string(), "4.5454545");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn npv(&mut self, rate: &impl DecimalOperand, flows: &[Decimal]) -> Decimal {
        let rate = rate.as_decimal();
        let operands = core::iter::once(&*rate).chain(flows);
        if let Some(x) = operands
            .clone()
            .find(|x| x.is_signaling())
            .or_else(|| operands.clone().find(|x| x.is_nan()))
        {
            return self.round(x);
        }
        if flows.is_empty() || flows.iter().any(|x| !x.is_finite()) {
            return self.invalid();
        }
        if let [immediate] = flows {
            return if !rate.is_finite() || *rate <= -Decimal::ONE {
                self.invalid()
            } else {
                self.round(immediate)
            };
        }
        let q = match growth(&rate) {
            Ok(q) => q,
            Err(ConversionError::Range) => return self.limit(),
            Err(_) => return self.invalid(),
        };
        let periods = flows.len() - 1;
        if !rate.is_zero() && periods > MAX_DIGITS / q.precision() {
            return self.limit();
        }

        // Clear the common denominator before summing. Horner evaluation
        // keeps the signed payments together until cancellation is complete.
        let mut cx = Self::UNLIMITED.with_rounding(self.rounding);
        let numerator = cx.polyval(&q, flows);
        let Ok(numerator) = exact(&cx, numerator) else {
            return self.limit();
        };
        if rate.is_zero() {
            return self.round(&numerator);
        }
        // Both factors in the exponent product are bounded by MAX_DIGITS.
        let denominator = Decimal::raw(false, q.coeff.pow(periods), q.exp * periods as i64);
        self.div(&numerator, &denominator)
    }
}

/// Convert a positive growth factor back to a rate without losing the bracket.
fn rate_from_growth(q: &Decimal) -> Result<Decimal, ConversionError> {
    let mut cx = Context::UNLIMITED;
    let r = cx.sub(q, &Decimal::ONE);
    exact(&cx, r)
}

impl Decimal {
    /// Bisect a bracket for an internal rate of return, in rate units.
    /// The flow at index zero is due immediately. Supply two finite rates
    /// above −1 with opposite NPV signs or an exact endpoint root.
    ///
    /// Multiplication by the strictly positive common denominator preserves
    /// the sign. Bisection uses exact polynomial signs. A schedule with
    /// several sign changes may have multiple solutions. A bracket does
    /// not guarantee uniqueness or detect all even-multiplicity roots.
    ///
    /// ```
    /// use numkit::{Decimal, RootStop};
    /// let flows = [-100, 110].map(Decimal::from);
    /// let r = Decimal::irr(&flows, Decimal::ZERO, Decimal::new(2, 1), 10)?;
    /// assert_eq!(r.stop, RootStop::Exact);
    /// assert_eq!(r.lower, Decimal::new(1, 1));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs, fewer than two flows, all-zero schedules,
    /// invalid or unbracketed rates and arithmetic range errors. Aligning
    /// each nonzero rate with one is limited to 100,000 digits. The exact
    /// polynomial search is subject to [`Context::UNLIMITED`] limits.
    pub fn irr(
        flows: &[Self],
        lower: Self,
        upper: Self,
        limit: u32,
    ) -> Result<RootBracket<Self>, ConversionError> {
        if flows.len() < 2 || flows.iter().all(Self::is_zero) {
            return Err(ConversionError::Invalid);
        }
        let mut bracket = Self::try_polyroot(flows, growth(&lower)?, growth(&upper)?, limit)?;
        bracket.lower = rate_from_growth(&bracket.lower)?;
        bracket.upper = rate_from_growth(&bracket.upper)?;
        Ok(bracket)
    }
}
