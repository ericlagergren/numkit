//! Fixed coupons at regular intervals with settlement between payment dates.

mod first;

use alloc::vec::Vec;
use core::{cmp::Ordering, ops::RangeInclusive};

pub use first::FirstCouponPeriod;

use super::{
    Context, ConversionError, Decimal, FixedCouponBond, RootBracket, discounted, exact, growth,
};
use crate::{Interval, Rational, Rounding, roots::bisect};

/// Who receives the next regular cash coupon. The buyer always receives
/// the principal at maturity and all coupons after the next one.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum CouponEntitlement {
    /// The buyer receives the next coupon and pays accrued interest.
    Cum,
    /// The seller retains the next coupon and compensates the buyer
    /// for the unelapsed fraction of the period.
    Ex,
}

/// Price enclosures at a settlement instant inside a regular coupon period.
/// The period starts just after the last payment. [`Interval::try_round_to`]
/// can decide whether either price is unambiguous at a given scale.
#[must_use]
#[derive(Clone, Debug, PartialEq)]
pub struct BondSettlement {
    /// Full price payable, including accrued interest.
    pub dirty: Interval<Decimal>,
    /// Signed linear accrual. For ex-coupon settlement this is nonpositive.
    pub accrued: Interval<Decimal>,
    /// Quoted price, equal to dirty price less accrued interest.
    pub clean: Interval<Decimal>,
}

impl FixedCouponBond {
    /// Enclose the clean price, accrued interest and dirty price for an
    /// effective yield per period. Supply the exact fraction of the current
    /// coupon period already elapsed, from zero inclusive to one exclusive.
    /// For example, under actual days per coupon period, 30 days into a
    /// 182-day period gives `Rational::new(30, 182)?`.
    ///
    /// The number of remaining payments includes the upcoming coupon.
    /// On a payment date, advance the schedule, reduce the outstanding
    /// payment count and pass zero. The buyer receives the next coupon.
    /// Use [`Self::settlement_bounds_with`] for ex-coupon settlement.
    ///
    /// ```
    /// use numkit::{Decimal as D, FixedCouponBond, Rational, Rounding};
    /// let bond = FixedCouponBond::new(D::from(100), D::from(5), 10)?;
    /// let quote = bond.settlement_bounds(&D::new(5, 2), &Rational::new(1, 2)?, 32)?;
    /// type Cents = numkit::Fixed64<2>;
    /// let clean = quote.clean.try_round_to::<Cents>(Rounding::HalfEven)?;
    /// assert_eq!(clean, Some(Cents::from_raw(9997)));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects nonfinite yields, yields at or below −1, fractions outside
    /// [0, 1), precision outside 1 through 4,096 significant digits or a
    /// fraction component above 8,192 bits. Propagates [`Self::price`]
    /// errors and limits on outward power evaluation.
    pub fn settlement_bounds(
        &self,
        rate: &Decimal,
        elapsed: &Rational,
        precision: usize,
    ) -> Result<BondSettlement, ConversionError> {
        self.settlement_bounds_with(rate, elapsed, CouponEntitlement::Cum, precision)
    }

    /// Enclose prices under an explicit entitlement to the next coupon.
    /// Supply the elapsed fraction f in [0, 1) and keep the next payment
    /// date in the schedule for either convention. With [`CouponEntitlement::Ex`]
    /// the buyer receives no coupon at that date but still receives any
    /// principal due. For cash coupon C the signed accrual is C(f−1).
    /// At f = 0 this convention gives −C. The caller chooses entitlement
    /// from the contract, independently of the elapsed fraction.
    ///
    /// ```
    /// use numkit::{CouponEntitlement, Decimal as D, FixedCouponBond, Interval, Rational};
    /// let bond = FixedCouponBond::new(D::from(121), D::from(6), 1)?;
    /// let half = Rational::new(1, 2)?;
    /// let quote = bond.settlement_bounds_with(&D::new(21, 2), &half, CouponEntitlement::Ex, 20)?;
    /// assert_eq!(quote.dirty, Interval::singleton(D::from(110))?);
    /// assert_eq!(quote.accrued, Interval::singleton(D::from(-3))?);
    /// assert_eq!(quote.clean, Interval::singleton(D::from(113))?);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The same rate, fraction, precision and arithmetic limits apply
    /// as for [`Self::settlement_bounds`].
    pub fn settlement_bounds_with(
        &self,
        rate: &Decimal,
        elapsed: &Rational,
        entitlement: CouponEntitlement,
        precision: usize,
    ) -> Result<BondSettlement, ConversionError> {
        if precision > 4096
            || elapsed.numerator_limbs().len() > 128
            || elapsed.denominator_limbs().len() > 128
        {
            return Err(ConversionError::Range);
        }
        if *elapsed < Rational::ZERO || *elapsed >= Rational::ONE {
            return Err(ConversionError::Invalid);
        }
        let mut cx = Context::new(precision).map_err(|_| ConversionError::Range)?;
        let q = growth(rate)?;
        let ex = entitlement == CouponEntitlement::Ex && !self.coupon.is_zero();
        let flows = self.transferred_cash(entitlement)?;
        let initial = price_range(rate, &flows, cx)?;
        if !ex && *elapsed == Rational::ZERO {
            return Ok(BondSettlement {
                clean: initial.clone(),
                accrued: Interval::singleton(Decimal::ZERO)?,
                dirty: initial,
            });
        }
        let fraction = Interval::from_rational(elapsed, &mut cx)?;
        // Subtract one exactly before rounding the signed fraction.
        // A rounded elapsed fraction can already include one near maturity.
        let coupon = Interval::singleton(self.coupon.clone())?;
        let accrued = if ex {
            let signed = Interval::from_rational(&(elapsed - Rational::ONE), &mut cx)?;
            coupon.mul_with(&signed, &mut cx)?
        } else {
            coupon.mul_with(&fraction, &mut cx)?
        };
        let dirty = if rate.is_zero() || *elapsed == Rational::ZERO {
            initial
        } else {
            let base = Interval::singleton(q)?;
            let factor = if *elapsed == Rational::new(1, 2)? {
                base.sqrt_with(&mut cx)?
            } else {
                base.pow_with(&fraction, &mut cx)?
            };
            initial.mul_with(&factor, &mut cx)?
        };
        let clean = dirty.sub_with(&accrued, &mut cx)?;
        Ok(BondSettlement {
            dirty,
            accrued,
            clean,
        })
    }

    /// Bracket the unique effective periodic yield at a quoted clean
    /// price between coupon dates. With elapsed fraction f, all remaining
    /// payment times t − f are positive. Dirty price strictly decreases
    /// with yield and accrued interest is independent of the yield.
    ///
    /// Supply ordered rates above −1. An enclosure wholly above or below
    /// the requested price establishes the sign. Only exact equality
    /// produces a singleton. When the sign is uncertain at a midpoint,
    /// both endpoints survive and the result reports
    /// [`crate::RootStop::UncertainSign`]. Retry with higher precision.
    /// The budget counts midpoint evaluations only.
    ///
    /// # Errors
    ///
    /// As for [`Self::settlement_bounds`]. Rejects nonfinite prices and
    /// invalid or unbracketed rates. Returns [`ConversionError::Inexact`]
    /// for unresolved endpoint signs. Propagates exact midpoint errors.
    pub fn yield_from_clean_price(
        &self,
        price: &Decimal,
        elapsed: &Rational,
        lower: Decimal,
        upper: Decimal,
        precision: usize,
        limit: u32,
    ) -> Result<RootBracket<Decimal>, ConversionError> {
        self.yield_from_clean_price_with(
            price,
            elapsed,
            CouponEntitlement::Cum,
            lower..=upper,
            precision,
            limit,
        )
    }

    /// Bracket the effective periodic yield using the specified next-coupon
    /// entitlement for every trial settlement. Supply an inclusive range
    /// of rates above −1. The ex-coupon clean price strictly exceeds the
    /// cash coupon times the unelapsed fraction at any finite yield.
    /// All remaining cash flows are nonnegative and redemption is positive,
    /// so the clean price is strictly decreasing under either convention.
    ///
    /// # Errors
    ///
    /// The same bracket, work and sign checks apply as for
    /// [`Self::yield_from_clean_price`]. Settlement errors propagate.
    pub fn yield_from_clean_price_with(
        &self,
        price: &Decimal,
        elapsed: &Rational,
        entitlement: CouponEntitlement,
        rates: RangeInclusive<Decimal>,
        precision: usize,
        limit: u32,
    ) -> Result<RootBracket<Decimal>, ConversionError> {
        bracket(price, rates, limit, |rate| {
            self.settlement_bounds_with(rate, elapsed, entitlement, precision)
        })
    }

    /// Recover the face amount from the exact regular redemption.
    fn principal(&self) -> Result<Decimal, ConversionError> {
        if self.coupon.is_zero() {
            return Ok(self.redemption.clone());
        }
        let mut work = Context::UNLIMITED;
        let face = work.sub(&self.redemption, &self.coupon);
        exact(&work, face)
    }

    /// Form the transferred cash flows including the zero at time zero.
    fn transferred_cash(
        &self,
        entitlement: CouponEntitlement,
    ) -> Result<Vec<Decimal>, ConversionError> {
        let mut flows = self.flows(Decimal::ZERO);
        if entitlement == CouponEntitlement::Ex && !self.coupon.is_zero() {
            // Remove only the upcoming coupon before discounting. The
            // final payment includes principal even in the last period.
            let payment = flows.get_mut(1).ok_or(ConversionError::Invalid)?;
            *payment = if self.periods == 1 {
                self.principal()?
            } else {
                Decimal::ZERO
            };
        }
        Ok(flows)
    }
}

/// Price an explicit flow vector in both directions.
fn price_range(
    rate: &Decimal,
    flows: &[Decimal],
    cx: Context,
) -> Result<Interval<Decimal>, ConversionError> {
    Interval::new(
        discounted(rate, flows, &mut cx.with_rounding(Rounding::Floor))?,
        discounted(rate, flows, &mut cx.with_rounding(Rounding::Ceiling))?,
    )
}

/// Require an exact root or opposite certified endpoint signs.
fn bracket(
    price: &Decimal,
    rates: RangeInclusive<Decimal>,
    limit: u32,
    value: impl Fn(&Decimal) -> Result<BondSettlement, ConversionError>,
) -> Result<RootBracket<Decimal>, ConversionError> {
    let (lower, upper) = rates.into_inner();
    if !lower.is_finite() || !upper.is_finite() {
        return Err(ConversionError::NonFinite);
    }
    if lower <= -Decimal::ONE {
        return Err(ConversionError::Invalid);
    }
    bisect(
        core::iter::once(price),
        lower,
        upper,
        limit,
        |rate| {
            let image = value(rate)?.clean;
            let (lo, hi) = image.as_bounds();
            Ok(if lo > price {
                Some(Ordering::Greater)
            } else if hi < price {
                Some(Ordering::Less)
            } else if lo == hi {
                Some(Ordering::Equal)
            } else {
                None
            })
        },
        Decimal::mean_exact,
    )
}
