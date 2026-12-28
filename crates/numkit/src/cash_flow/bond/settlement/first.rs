//! One short or long first coupon followed by regular payments.

mod schedule;

use core::ops::RangeInclusive;

use super::{BondSettlement, CouponEntitlement, FixedCouponBond, bracket, growth, price_range};
use crate::{Context, ConversionError, Decimal, Interval, Rational, RootBracket};

/// The current first coupon period of a fixed-coupon schedule. Its
/// single cash coupon is prorated linearly by the period length.
/// Every subsequent coupon has the regular amount and spacing.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FirstCouponPeriod {
    /// Length L in regular periods.
    length: Rational,
    /// Remaining time L(1−f) in regular periods.
    remaining: Rational,
    /// Signed fraction of the regular cash coupon to accrue.
    accrual: Rational,
    /// Recipient of the one prorated coupon.
    entitlement: CouponEntitlement,
}

impl FirstCouponPeriod {
    /// Supply the length L in regular periods and the fraction f of
    /// this first period already elapsed. For example, L = 3/2 and
    /// f = 1/3 leave exactly one regular period to the first payment.
    /// The caller supplies the fractions and coupon entitlement.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] unless 0 < L ≤ 2 and
    /// 0 ≤ f < 1. Each reduced input numerator and denominator may
    /// occupy at most 8,192 bits, else [`ConversionError::Range`].
    pub fn new(
        length: Rational,
        elapsed: Rational,
        entitlement: CouponEntitlement,
    ) -> Result<Self, ConversionError> {
        for value in [&length, &elapsed] {
            if value.numerator_limbs().len() > 128 || value.denominator_limbs().len() > 128 {
                return Err(ConversionError::Range);
            }
        }
        if length <= Rational::ZERO
            || length > Rational::from_integer(2)
            || elapsed < Rational::ZERO
            || elapsed >= Rational::ONE
        {
            return Err(ConversionError::Invalid);
        }
        // Each product has at most 16,384 bits per component. Subtract
        // before decimal conversion to preserve the time near payment.
        let remaining = &length * (Rational::ONE - &elapsed);
        let accrual = match entitlement {
            CouponEntitlement::Cum => &length * elapsed,
            CouponEntitlement::Ex => -&remaining,
        };
        Ok(Self {
            length,
            remaining,
            accrual,
            entitlement,
        })
    }

    /// Form q^T for 0 < T ≤ 2. Split off any full period exactly
    /// before converting the fractional exponent to a decimal interval.
    fn growth_factor(
        time: &Rational,
        q: &Decimal,
        cx: &mut Context,
    ) -> Result<Interval<Decimal>, ConversionError> {
        let base = Interval::singleton(q.clone())?;
        if *time == Rational::ONE {
            return Ok(base);
        }
        if *time == Rational::from_integer(2) {
            return base.square_with(cx);
        }
        let long = *time > Rational::ONE;
        let fraction = if long {
            time - Rational::ONE
        } else {
            time.clone()
        };
        let factor = if fraction == Rational::new(1, 2)? {
            base.sqrt_with(cx)?
        } else {
            let exponent = Interval::from_rational(&fraction, cx)?;
            base.pow_with(&exponent, cx)?
        };
        if long {
            base.mul_with(&factor, cx)
        } else {
            Ok(factor)
        }
    }
}

impl FixedCouponBond {
    /// Enclose dirty price, signed accrual and clean price when the
    /// first coupon has length L in regular periods. The next payment
    /// counts as one payment even when L > 1. Its coupon is C·L, with
    /// C the regular cash coupon. For an elapsed fraction f the buyer
    /// pays accrued C·L·f under cum-coupon settlement or receives
    /// C·L·(1−f) under ex-coupon settlement. Principal is always retained.
    ///
    /// ```
    /// use numkit::{CouponEntitlement, Decimal as D, FirstCouponPeriod, FixedCouponBond};
    /// use numkit::{Interval, Rational};
    /// let bond = FixedCouponBond::new(D::from(100), D::from(6), 1)?;
    /// let period = FirstCouponPeriod::new(Rational::new(1, 2)?, Rational::ZERO,
    ///                                     CouponEntitlement::Cum)?;
    /// let result = bond.first_coupon_bounds(&D::ZERO, &period, 16)?;
    /// assert_eq!(result.dirty, Interval::singleton(D::from(103))?);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires a finite rate above −1 and 1 to 4,096 digits.
    /// Propagates arithmetic and power limits as in
    /// [`Self::settlement_bounds_with`].
    pub fn first_coupon_bounds(
        &self,
        rate: &Decimal,
        period: &FirstCouponPeriod,
        precision: usize,
    ) -> Result<BondSettlement, ConversionError> {
        if period.length == Rational::ONE {
            let elapsed = Rational::ONE - &period.remaining;
            return self.settlement_bounds_with(rate, &elapsed, period.entitlement, precision);
        }
        self.price_schedule(rate, period, None, precision)
    }

    /// Price at the next payment date before discounting to settlement.
    /// A supplied last length always corresponds to a distinct later date.
    fn price_schedule(
        &self,
        rate: &Decimal,
        period: &FirstCouponPeriod,
        last: Option<&Rational>,
        precision: usize,
    ) -> Result<BondSettlement, ConversionError> {
        if precision > 4096 {
            return Err(ConversionError::Range);
        }
        let mut cx = Context::new(precision).map_err(|_| ConversionError::Range)?;
        let q = growth(rate)?;
        let mut value = if let Some(length) = last {
            self.later_payments(rate, &q, length, &mut cx)?
        } else {
            let flows = self.transferred_cash(CouponEntitlement::Ex)?;
            let payments = flows.get(1..).ok_or(ConversionError::Invalid)?;
            price_range(rate, payments, cx)?
        };
        let coupon = Interval::singleton(self.coupon.clone())?;
        if period.entitlement == CouponEntitlement::Cum && !self.coupon.is_zero() {
            let length = Interval::from_rational(&period.length, &mut cx)?;
            let first = coupon.mul_with(&length, &mut cx)?;
            value = value.add_with(&first, &mut cx)?;
        }
        let dirty = if rate.is_zero() {
            value
        } else {
            let factor = FirstCouponPeriod::growth_factor(&period.remaining, &q, &mut cx)?;
            value.div_with(&factor, &mut cx)?
        };
        let weight = Interval::from_rational(&period.accrual, &mut cx)?;
        let accrued = coupon.mul_with(&weight, &mut cx)?;
        let clean = dirty.sub_with(&accrued, &mut cx)?;
        Ok(BondSettlement {
            dirty,
            accrued,
            clean,
        })
    }

    /// Bracket an effective regular-period yield at a quoted clean price
    /// during an irregular first coupon. Every remaining payment time
    /// is positive. Redemption is positive, and the signed accrual is
    /// independent of yield, so clean price strictly decreases.
    ///
    /// # Errors
    ///
    /// Uses the bracket and sign rules of [`Self::yield_from_clean_price_with`].
    /// Propagates errors from [`Self::first_coupon_bounds`].
    pub fn yield_from_first_coupon_clean_price(
        &self,
        price: &Decimal,
        period: &FirstCouponPeriod,
        rates: RangeInclusive<Decimal>,
        precision: usize,
        limit: u32,
    ) -> Result<RootBracket<Decimal>, ConversionError> {
        if period.length == Rational::ONE {
            let elapsed = Rational::ONE - &period.remaining;
            return self.yield_from_clean_price_with(
                price,
                &elapsed,
                period.entitlement,
                rates,
                precision,
                limit,
            );
        }
        bracket(price, rates, limit, |rate| {
            self.first_coupon_bounds(rate, period, precision)
        })
    }
}
