//! Fixed cash coupons at equally spaced dates.

mod settlement;
use alloc::vec::Vec;

pub use settlement::{BondSettlement, CouponEntitlement, FirstCouponPeriod};

use super::{Context, ConversionError, Decimal, MAX_DIGITS, RootBracket, Status, exact, growth};

/// A noncallable bond settled immediately after a coupon date. The next
/// payment is one full period away. All rates are effective per period.
/// Accrued interest is zero, so clean and dirty prices coincide.
///
/// ```
/// use numkit::{Context, Decimal, FixedCouponBond};
/// let bond = FixedCouponBond::new(Decimal::from(100), Decimal::from(5), 10)?;
/// let mut cx = Context::new(16)?;
/// let y = Decimal::new(5, 2);
/// assert_eq!(bond.price(&y, &mut cx)?, Decimal::from(100));
/// let bracket = bond.yield_to_maturity(&Decimal::from(100), Decimal::ZERO,
///                                      Decimal::new(1, 1), 8)?;
/// assert_eq!(bracket.lower, y);
/// assert_eq!(bracket.upper, y);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct FixedCouponBond {
    /// Cash amount per period, including a zero coupon.
    coupon: Decimal,
    /// Face value plus the final coupon, summed exactly at construction.
    redemption: Decimal,
    /// Number of remaining coupon periods, including the redemption date.
    periods: u32,
}

/// Price and yield sensitivities, each rounded once from an exact ratio.
#[derive(Clone, Debug, PartialEq)]
pub struct BondMeasures {
    /// Present value of all remaining coupons and principal.
    pub price: Decimal,
    /// Present-value weighted mean payment time in periods.
    pub macaulay_duration: Decimal,
    /// Minus the first yield derivative of price divided by price.
    pub modified_duration: Decimal,
    /// Second yield derivative of price divided by price.
    pub convexity: Decimal,
}

impl FixedCouponBond {
    /// Construct from positive face value, nonnegative cash coupon per
    /// period and the count of remaining payments. The coupon is an amount
    /// in the same currency as the face value.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite or invalid amounts and zero remaining periods.
    /// Allows at most 10,000 periods and 100,000 digits for the repeated
    /// coupon coefficients and the alignment of the final payment.
    pub fn new(face: Decimal, coupon: Decimal, periods: u32) -> Result<Self, ConversionError> {
        if !face.is_finite() || !coupon.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if face <= Decimal::ZERO || coupon < Decimal::ZERO || periods == 0 {
            return Err(ConversionError::Invalid);
        }
        let coupon = if coupon.is_zero() {
            Decimal::ZERO
        } else {
            coupon
        };
        if periods > 10_000
            || coupon.precision() > MAX_DIGITS / periods as usize
            || face.precision() > MAX_DIGITS
        {
            return Err(ConversionError::Range);
        }
        let redemption = if coupon.is_zero() {
            face
        } else {
            let span =
                face.adjusted().max(coupon.adjusted()) - face.exponent().min(coupon.exponent());
            if span >= MAX_DIGITS as i64 {
                return Err(ConversionError::Range);
            }
            let mut work = Context::UNLIMITED;
            let total = work.add(&face, &coupon);
            exact(&work, total)?
        };
        Ok(Self {
            coupon,
            redemption,
            periods,
        })
    }

    /// Include the settlement flow at time zero for the NPV and IRR kernels.
    fn flows(&self, initial: Decimal) -> Vec<Decimal> {
        let mut flows = Vec::with_capacity(self.periods as usize + 1);
        flows.push(initial);
        flows.resize(self.periods as usize, self.coupon.clone());
        flows.push(self.redemption.clone());
        flows
    }

    /// Price at a periodic yield greater than −1. The caller's context
    /// rounds the final result and accumulates the division flags.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite or invalid yields. Returns `Range` if the exact
    /// work or final result exceeds the limits of [`Context::npv`] and
    /// `Inexact` for a repeating price in an exact context.
    pub fn price(&self, rate: &Decimal, cx: &mut Context) -> Result<Decimal, ConversionError> {
        if !rate.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if *rate <= -Decimal::ONE {
            return Err(ConversionError::Invalid);
        }
        discounted(rate, &self.flows(Decimal::ZERO), cx)
    }

    /// Price, Macaulay duration, modified duration and convexity. No
    /// intermediate rounding of the price enters the sensitivities.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite yields and yields at or below −1. Returns `Range`
    /// on exact-work or output overflow. The power of the growth factor is
    /// limited to 100,000 coefficient digits using the NPV bound. A repeating
    /// result in an exact context gives `Inexact`.
    pub fn measures(
        &self,
        rate: &Decimal,
        cx: &mut Context,
    ) -> Result<BondMeasures, ConversionError> {
        let q = growth(rate)?;
        let n = self.periods as usize;
        if n > MAX_DIGITS / q.precision() {
            return Err(ConversionError::Range);
        }
        // Clear the common denominator q^n. The three Horner recurrences
        // weight payment t by 1, t and t(t+1), respectively.
        let mut work = Context::UNLIMITED;
        let (mut total, mut first, mut second) = (Decimal::ZERO, Decimal::ZERO, Decimal::ZERO);
        for t in 1..=self.periods {
            let cash = if t == self.periods {
                &self.redemption
            } else {
                &self.coupon
            };
            let linear = work.mul(cash, &Decimal::from(t));
            let quadratic = work.mul(&linear, &Decimal::from(t + 1));
            total = work.fma(&total, &q, cash);
            first = work.fma(&first, &q, &linear);
            second = work.fma(&second, &q, &quadratic);
            if !total.is_finite() || !first.is_finite() || !second.is_finite() {
                return Err(ConversionError::Range);
            }
        }
        let once = work.mul(&total, &q);
        let twice = work.mul(&once, &q);
        let twice = exact(&work, twice)?;
        let denominator = Decimal::raw(false, q.coeff.pow(n), q.exp * i64::from(self.periods));
        let mut divide = |num: &Decimal, den: &Decimal| {
            let mut local = *cx;
            local.clear_status();
            let value = local.div(num, den);
            finish(cx, &local, value)
        };
        Ok(BondMeasures {
            price: divide(&total, &denominator)?,
            macaulay_duration: divide(&first, &total)?,
            modified_duration: divide(&first, &once)?,
            convexity: divide(&second, &twice)?,
        })
    }

    /// Bracket the unique periodic yield for a positive price. Nonnegative
    /// cash flows and a positive redemption make price strictly decreasing
    /// on yields above −1. The returned bracket records the stopping reason.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite or nonpositive prices and propagates bracket,
    /// rate and work-limit errors from [`Decimal::irr`].
    pub fn yield_to_maturity(
        &self,
        price: &Decimal,
        lower: Decimal,
        upper: Decimal,
        limit: u32,
    ) -> Result<RootBracket<Decimal>, ConversionError> {
        if !price.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if *price <= Decimal::ZERO {
            return Err(ConversionError::Invalid);
        }
        Decimal::irr(&self.flows(-price), lower, upper, limit)
    }
}

/// Discount the actual payments transferred to the buyer.
fn discounted(
    rate: &Decimal,
    flows: &[Decimal],
    cx: &mut Context,
) -> Result<Decimal, ConversionError> {
    let mut work = *cx;
    work.clear_status();
    let price = work.npv(rate, flows);
    finish(cx, &work, price)
}

/// Keep earlier caller conditions separate from this particular quotient.
fn finish(cx: &mut Context, work: &Context, value: Decimal) -> Result<Decimal, ConversionError> {
    let flags = work.status();
    cx.raise(flags);
    if flags.intersects(Status::OVERFLOW | Status::INSUFFICIENT_STORAGE) {
        Err(ConversionError::Range)
    } else if !value.is_finite() {
        Err(if cx.exact {
            ConversionError::Inexact
        } else {
            ConversionError::Range
        })
    } else {
        Ok(value)
    }
}
