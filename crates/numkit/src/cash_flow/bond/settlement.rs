//! Fixed coupons at regular intervals with settlement between payment dates.

use core::cmp::Ordering;

use super::{Context, ConversionError, Decimal, FixedCouponBond, RootBracket, growth};
use crate::{Interval, Rational, Rounding, roots::bisect};

/// Price enclosures at a settlement instant inside a regular coupon period.
/// The period starts just after the last payment. Linear accrual assumes
/// the buyer receives the entire next coupon. The [`Interval::try_round_to`]
/// method can decide whether either price is unambiguous at a given scale.
#[must_use]
#[derive(Clone, Debug, PartialEq)]
pub struct BondSettlement {
    /// Full price payable, including accrued interest.
    pub dirty: Interval<Decimal>,
    /// Linear interest accrued since the preceding coupon date.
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
    /// payment count and pass zero. Irregular coupons and ex-coupon
    /// settlement require a different cash-flow model.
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
        let initial = Interval::new(
            self.price(rate, &mut cx.with_rounding(Rounding::Floor))?,
            self.price(rate, &mut cx.with_rounding(Rounding::Ceiling))?,
        )?;
        if *elapsed == Rational::ZERO {
            return Ok(BondSettlement {
                clean: initial.clone(),
                accrued: Interval::singleton(Decimal::ZERO)?,
                dirty: initial,
            });
        }
        let fraction = Interval::from_rational(elapsed, &mut cx)?;
        let accrued = Interval::singleton(self.coupon.clone())?.mul_with(&fraction, &mut cx)?;
        let dirty = if rate.is_zero() {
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
        if !lower.is_finite() || !upper.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if lower <= -Decimal::ONE {
            return Err(ConversionError::Invalid);
        }
        bisect(
            core::slice::from_ref(price),
            lower,
            upper,
            limit,
            |rate| {
                let image = self.settlement_bounds(rate, elapsed, precision)?.clean;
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
}
