//! A fixed-coupon schedule with optional irregular periods at both ends.

use core::ops::RangeInclusive;

use numkit::{Context, ConversionError, Decimal, Interval, Rational, RootBracket};

use super::{super::coupon_pv_range, BondSettlement, FirstCouponPeriod, FixedCouponBond, bracket};

/// Raise a positive interval to an unsigned 32-bit power with outward rounding.
fn pow_u32(
    mut base: Interval<Decimal>,
    mut exp: u32,
    cx: &mut Context,
) -> Result<Interval<Decimal>, ConversionError> {
    let mut acc: Option<Interval<Decimal>> = None;
    while exp != 0 {
        if exp & 1 != 0 {
            acc = Some(match acc {
                Some(a) => a.mul_with(&base, cx)?,
                None => base.clone(),
            });
        }
        exp >>= 1;
        if exp != 0 {
            base = base.square_with(cx)?;
        }
    }
    match acc {
        Some(a) => Ok(a),
        None => Interval::singleton(Decimal::ONE)?.round_with(cx),
    }
}

impl FixedCouponBond {
    /// Check the last length before any shortcut, including zero coupons.
    /// A single date has only one period and cannot have two lengths.
    fn use_first_only(
        &self,
        first: &FirstCouponPeriod,
        last: &Rational,
    ) -> Result<bool, ConversionError> {
        if *last <= Rational::ZERO || *last > Rational::from_integer(2) {
            return Err(ConversionError::Invalid);
        }
        if self.periods == 1 {
            if *last != first.length {
                return Err(ConversionError::Invalid);
            }
            return Ok(true);
        }
        Ok(*last == Rational::ONE)
    }

    /// Value payments after the upcoming date at that date. The terminal
    /// amount includes principal and one prorated final coupon, discounted
    /// for H periods and then for N−2 full periods. The intermediate
    /// coupons vanish for two dates or a zero coupon.
    pub(super) fn later_payments(
        &self,
        rate: &Decimal,
        base: &Interval<Decimal>,
        last: &Rational,
        cx: &mut Context,
    ) -> Result<Interval<Decimal>, ConversionError> {
        let mut tail = Interval::singleton(self.face().clone())?;
        if !self.coupon.is_zero() {
            let length = Interval::from_rational(last, cx)?;
            let coupon = Interval::singleton(self.coupon.clone())?;
            tail = tail.add_with(&coupon.mul_with(&length, cx)?, cx)?;
        }
        if !rate.is_zero() {
            let growth = FirstCouponPeriod::growth_factor(last, base, cx)?;
            tail = tail.div_with(&growth, cx)?;
            if self.periods > 2 {
                let discount = pow_u32(base.recip_with(cx)?, self.periods - 2, cx)?;
                tail = tail.mul_with(&discount, cx)?;
            }
        }
        if self.periods == 2 || self.coupon.is_zero() {
            return Ok(tail);
        }
        let regular = coupon_pv_range(rate, self.periods - 2, &self.coupon, *cx)?;
        regular.add_with(&tail, cx)
    }

    /// Enclose settlement prices for a schedule with a possibly irregular
    /// first and last coupon. The first period controls signed accrual
    /// and entitlement to the upcoming coupon. The last coupon is prorated
    /// linearly by its length in regular periods. All intervening coupons
    /// are regular. The payment count includes both ends.
    ///
    /// **With one payment left, both lengths must match.** The first and
    /// last period then describe the same single coupon. Its entitlement
    /// applies once, and principal always goes to the buyer.
    ///
    /// ```
    /// use numkit::{Decimal as D, Interval, Rational};
    /// use numkit_finance::{CouponEntitlement, FirstCouponPeriod, FixedCouponBond};
    /// let bond = FixedCouponBond::new(D::from(100), D::from(6), 2)?;
    /// let first = FirstCouponPeriod::new(Rational::ONE, Rational::ZERO,
    ///                                      CouponEntitlement::Ex)?;
    /// let result = bond.schedule_bounds(&D::ZERO, &first, &Rational::new(1, 2)?, 16)?;
    /// assert_eq!(result.dirty, Interval::singleton(D::from(103))?);
    /// assert_eq!(result.clean, Interval::singleton(D::from(109))?);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for conflicting lengths
    /// or a last length outside (0, 2]. Rate, precision and arithmetic
    /// limits are the same as for [`Self::first_coupon_bounds`].
    pub fn schedule_bounds(
        &self,
        rate: &Decimal,
        first: &FirstCouponPeriod,
        last: &Rational,
        precision: usize,
    ) -> Result<BondSettlement, ConversionError> {
        if self.use_first_only(first, last)? {
            return self.first_coupon_bounds(rate, first, precision);
        }
        self.price_schedule(rate, first, Some(last), precision)
    }

    /// Bracket the effective regular-period yield for a clean price with
    /// the schedule and coupon convention of [`Self::schedule_bounds`].
    /// Even when the first coupon stays with the seller, every payment
    /// is nonnegative and the final principal has a positive payment time.
    /// The clean price therefore decreases strictly with yield.
    ///
    /// # Errors
    ///
    /// Validates both lengths as in [`Self::schedule_bounds`] and uses
    /// the same bracket, precision and sign rules as
    /// [`Self::yield_from_first_coupon_clean_price`].
    pub fn yield_from_schedule_clean_price(
        &self,
        price: &Decimal,
        first: &FirstCouponPeriod,
        last: &Rational,
        rates: RangeInclusive<Decimal>,
        precision: usize,
        limit: u32,
    ) -> Result<RootBracket<Decimal>, ConversionError> {
        if self.use_first_only(first, last)? {
            return self.yield_from_first_coupon_clean_price(price, first, rates, precision, limit);
        }
        bracket(price, rates, limit, |rate| {
            self.price_schedule(rate, first, Some(last), precision)
        })
    }
}
