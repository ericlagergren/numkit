//! Power images of finite intervals and balls.

use super::{
    Arithmetic, Bid32, ConversionError, Convert, DecimalExpRound, Interval, IntervalEndpoint, Mean,
};
#[cfg(feature = "alloc")]
use super::{Context, Decimal, FloatContext};
use crate::Ball;

impl<T: Arithmetic + Convert> Interval<T> {
    /// Positive integral exponent. Square before multiplying different powers,
    /// so even powers retain the interior minimum at zero. With an odd power
    /// across zero, evaluate the two endpoints separately: using the larger
    /// absolute endpoint in both products would widen the shorter side.
    fn positive_power(
        self,
        n: u32,
        mut product: impl FnMut(&Self, Option<&Self>) -> Result<Self, ConversionError>,
    ) -> Result<Self, ConversionError> {
        let mut evaluate = |mut base: Self| {
            let mut left = n;
            let mut factor: Option<Self> = None;
            while left > 1 {
                if left & 1 != 0 {
                    factor = Some(match factor {
                        Some(f) => product(&f, Some(&base))?,
                        None => base.clone(),
                    });
                }
                base = product(&base, None)?;
                left >>= 1;
            }
            match factor {
                Some(f) => product(&f, Some(&base)),
                None => Ok(base),
            }
        };
        if n & 1 != 0 && self.contains_zero() && !self.is_singleton() {
            let lo = evaluate(Self::singleton(self.lo)?)?;
            let hi = evaluate(Self::singleton(self.hi)?)?;
            Self::new(lo.lo, hi.hi)
        } else {
            evaluate(self)
        }
    }
}

impl<T: IntervalEndpoint> Interval<T> {
    /// Enclose integer powers using outward-rounded products. The zeroth
    /// power encloses one, including at zero. Negative powers start from
    /// the reciprocal. Intermediate bounds can widen the result.
    /// BID and DPD intervals also have a directed endpoint kernel
    /// in `try_powi` that can give tighter bounds.
    ///
    /// # Errors
    ///
    /// A negative exponent with zero in the interval gives
    /// [`ConversionError::DivisionByZero`]. All intermediate bounds must fit.
    pub fn try_pown(self, n: i32) -> Result<Self, ConversionError> {
        match n {
            0 => Self::enclose(&Bid32::ONE),
            1 => Ok(self),
            _ => {
                let base = if n < 0 { self.try_recip()? } else { self };
                base.positive_power(n.unsigned_abs(), |x, y| match y {
                    Some(y) => x.try_mul(*y),
                    None => x.try_square(),
                })
            }
        }
    }
}

impl<T: IntervalEndpoint + DecimalExpRound> Interval<T> {
    /// Enclose the powers of a strictly positive base by an independent
    /// real exponent interval using exp(exponent × ln(base)).
    ///
    /// # Errors
    ///
    /// Rejects a nonpositive lower base bound, overflow or unresolved
    /// elementary rounding. Use [`Self::try_pown`] for signed bases.
    pub fn try_pow(self, exponent: Self) -> Result<Self, ConversionError> {
        self.try_ln()?.try_mul(exponent)?.try_exp()
    }
}

impl<T: IntervalEndpoint + Mean> Ball<T> {
    /// Enclose integer powers using the outward input interval and
    /// [`Interval::try_pown`], including for BID and DPD balls.
    ///
    /// # Errors
    ///
    /// Propagates [`Interval::try_pown`] errors. The endpoints, center and
    /// radius must fit.
    pub fn try_powi(self, n: i32) -> Result<Self, ConversionError> {
        Self::try_from_interval(self.try_interval()?.try_pown(n)?)
    }
}

impl<T: IntervalEndpoint + Mean + DecimalExpRound> Ball<T> {
    /// Enclose powers of a strictly positive ball by an independent exponent ball.
    ///
    /// # Errors
    ///
    /// Propagates [`Interval::try_pow`] errors. The endpoints, center and
    /// radius must fit.
    pub fn try_pow(self, exponent: Self) -> Result<Self, ConversionError> {
        Self::try_from_interval(self.try_interval()?.try_pow(exponent.try_interval()?)?)
    }
}

#[cfg(feature = "alloc")]
impl<T: Arithmetic + Convert> Interval<T> {
    /// Enclose reciprocals at the supplied precision.
    ///
    /// # Errors
    ///
    /// Rejects an interval containing zero or an unrepresentable bound.
    pub fn recip_with<C: FloatContext<Value = T>>(
        &self,
        cx: &mut C,
    ) -> Result<Self, ConversionError> {
        Self::singleton(C::ONE)?.div_with(self, cx)
    }

    /// Enclose integer powers with outward rounding at every step.
    /// The zeroth power is one, including at zero.
    ///
    /// # Errors
    ///
    /// A negative power rejects an interval containing zero. All intermediate
    /// bounds must fit the context.
    pub fn powi_with<C: FloatContext<Value = T>>(
        &self,
        n: i32,
        cx: &mut C,
    ) -> Result<Self, ConversionError> {
        match n {
            0 => Self::singleton(C::ONE)?.round_with(cx),
            1 => self.round_with(cx),
            _ => {
                let base = if n < 0 {
                    self.recip_with(cx)?
                } else {
                    self.clone()
                };
                base.positive_power(n.unsigned_abs(), |x, y| match y {
                    Some(y) => x.mul_with(y, cx),
                    None => x.square_with(cx),
                })
            }
        }
    }
}

#[cfg(feature = "alloc")]
impl Interval<Decimal> {
    /// Enclose positive bases raised to independent real exponents using
    /// outward logarithms, products and exponentials at the supplied precision.
    ///
    /// # Errors
    ///
    /// Rejects nonpositive base bounds, overflow or unresolved elementary rounding.
    pub fn pow_with(&self, exponent: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.ln_with(cx)?.mul_with(exponent, cx)?.exp_with(cx)
    }
}

#[cfg(feature = "alloc")]
impl<T: Arithmetic + Convert> Ball<T> {
    /// Enclose integer powers and recenter the resulting interval.
    ///
    /// # Errors
    ///
    /// Propagates [`Interval::powi_with`] errors. The endpoints, center and
    /// radius must fit the context.
    pub fn powi_with(
        &self,
        n: i32,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Self, ConversionError> {
        Self::from_interval_with(self.interval_with(cx)?.powi_with(n, cx)?, cx)
    }
}

#[cfg(feature = "alloc")]
impl Ball<Decimal> {
    /// Enclose powers of a strictly positive ball by an independent exponent ball.
    ///
    /// # Errors
    ///
    /// Propagates [`Interval::pow_with`] errors. The endpoints, center and
    /// radius must fit the context.
    pub fn pow_with(&self, exponent: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        let base = self.interval_with(cx)?;
        let exponents = exponent.interval_with(cx)?;
        Self::from_interval_with(base.pow_with(&exponents, cx)?, cx)
    }
}
