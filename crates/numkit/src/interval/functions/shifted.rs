//! Directed enclosures for shifted exponential and logarithm functions.

use crate::{
    Ball, Context, ConversionError, Decimal, Decoration, ExtendedInterval, Interval,
    Rounding::{Ceiling, Floor},
    Small,
    interval::directed,
    math::MATH_PLACES,
};

/// Both functions are increasing and have derivative one at zero.
enum Shifted {
    /// Natural exponential minus one.
    ExpM1,
    /// Natural logarithm of one plus the argument.
    Ln1p,
}

impl Shifted {
    /// Bound a single endpoint in a fresh directed context.
    fn bound(&self, x: &Decimal, cx: &mut Context) -> Decimal {
        if x.is_zero() {
            return cx.round(x);
        }
        if cx.exact {
            return cx.limit();
        }
        let p = cx.precision();
        // For x <= -3(p+1), exp(x) and this positive proxy both lie
        // strictly within one p-digit spacing above -1 after subtraction.
        // Avoid a working underflow even for the most negative inputs.
        if matches!(self, Self::ExpM1) && *x <= -Decimal::from(3 * (p + 1)) {
            return cx.sub(
                &Decimal::raw(false, Small(1), -(p as i64) - 1),
                &Decimal::ONE,
            );
        }
        // Through |x| <= 1/2 the remainder has magnitude at most x².
        // Keep its sign across underflow and powers of ten.
        if x.adjusted() < -(p as i64) - 1 {
            return match (self, cx.rounding) {
                (Self::ExpM1, Ceiling) => cx.fma(x, x, x),
                (Self::Ln1p, Floor) => cx.fma(&-x, x, x),
                _ => cx.round(x),
            };
        }

        // After the tiny case, the cancellation allowance is at most p+1.
        let places = p + 24 + x.adjusted().min(0).unsigned_abs() as usize;
        if places > MATH_PLACES {
            return cx.limit();
        }
        let mut work = Context {
            p: places,
            rounding: cx.rounding,
            ..Context::DEFAULT
        };
        let one = Decimal::ONE;
        let y = match self {
            Self::ExpM1 => {
                let u = work.exp_certified(x);
                work.sub(&u, &one)
            }
            Self::Ln1p if *x < Decimal::from(10) => {
                // Use the exact input, especially just above -1.
                let sum = work.add(&one, x);
                work.ln_certified(&sum)
            }
            Self::Ln1p => {
                // Adding one directly can overflow at the upper limit.
                // Both terms use the exact x, including the reciprocal.
                let r = work.div(&one, x);
                let sum = work.add(&one, &r);
                let main = work.ln_certified(x);
                let correction = work.ln_certified(&sum);
                work.add(&main, &correction)
            }
        };
        cx.raise(work.status());
        cx.round(&y)
    }
}

impl Interval<Decimal> {
    /// Enclose the natural exponential minus one, preserving signed zero.
    /// Directional bounds avoid cancellation near zero and underflow of
    /// the exponential near the limiting value −1.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Interval};
    /// let x = Interval::new(Decimal::ZERO, Decimal::ONE)?;
    /// let y = x.exp_m1_with(&mut Context::new(4)?)?;
    /// assert_eq!(y.into_bounds(), (Decimal::ZERO, Decimal::new(1719, 3)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Overflow or exhausted working precision returns [`ConversionError::Range`].
    /// An exact context accepts only zero arguments.
    pub fn exp_m1_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::new(
            directed(cx, Floor, |c| Shifted::ExpM1.bound(&self.lo, c))?,
            directed(cx, Ceiling, |c| Shifted::ExpM1.bound(&self.hi, c))?,
        )
    }

    /// Enclose the natural logarithm of one plus the input. Preserve
    /// signed zero and check the whole interval before arithmetic.
    ///
    /// # Errors
    ///
    /// A lower bound at or below −1 returns [`ConversionError::Invalid`].
    /// Other limits are those of [`Self::exp_m1_with`].
    pub fn ln_1p_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        if self.lo <= -Decimal::ONE {
            return Err(ConversionError::Invalid);
        }
        Self::new(
            directed(cx, Floor, |c| Shifted::Ln1p.bound(&self.lo, c))?,
            directed(cx, Ceiling, |c| Shifted::Ln1p.bound(&self.hi, c))?,
        )
    }
}

impl Ball<Decimal> {
    /// Enclose the natural exponential minus one over the input ball.
    /// The radius covers both distances from the rounded midpoint.
    ///
    /// # Errors
    ///
    /// Propagates [`Interval::exp_m1_with`] and ball conversion errors.
    pub fn exp_m1_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        // Recentering the endpoints −0 and +0 would lose a negative center.
        if self.is_singleton() && self.center().is_zero() {
            return Self::new(cx.round(self.center()), cx.round(&Decimal::ZERO));
        }
        Self::from_interval_with(self.interval_with(cx)?.exp_m1_with(cx)?, cx)
    }

    /// Enclose the natural logarithm of one plus the input ball.
    ///
    /// # Errors
    ///
    /// The outward input interval must lie strictly above −1.
    /// Propagates [`Interval::ln_1p_with`] and ball conversion errors.
    pub fn ln_1p_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        // Recentering the endpoints −0 and +0 would lose a negative center.
        if self.is_singleton() && self.center().is_zero() {
            return Self::new(cx.round(self.center()), cx.round(&Decimal::ZERO));
        }
        Self::from_interval_with(self.interval_with(cx)?.ln_1p_with(cx)?, cx)
    }
}

impl ExtendedInterval<Decimal> {
    /// Enclose the natural exponential minus one. The closed lower
    /// limit at negative infinity is −1. A missing upper bound stays
    /// unbounded. The result retains at most the input decoration.
    ///
    /// # Errors
    ///
    /// Required finite endpoints have the limits of [`Interval::exp_m1_with`].
    pub fn exp_m1_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.as_bounds() else {
            return Ok(self.clone());
        };
        let lower = directed(cx, Floor, |c| match lo {
            Some(x) => Shifted::ExpM1.bound(x, c),
            None => c.round(&-Decimal::ONE),
        })?;
        let upper = hi
            .map(|x| directed(cx, Ceiling, |c| Shifted::ExpM1.bound(x, c)))
            .transpose()?;
        Ok(Self::new(Some(lower), upper).weaken(self.decoration()))
    }

    /// Enclose the natural logarithm of one plus each value above −1.
    /// An interval containing both −1 and larger values gives a result
    /// unbounded below with decoration [`Decoration::Trv`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, Decoration, ExtendedInterval};
    /// let x = ExtendedInterval::new(Some(-Decimal::ONE), Some(Decimal::ZERO));
    /// let y = x.ln_1p_with(&mut Context::new(4)?)?;
    /// assert_eq!(y.decoration(), Decoration::Trv);
    /// assert_eq!(y.into_bounds(), Some((None, Some(Decimal::ZERO))));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Required finite endpoints have the limits of [`Interval::ln_1p_with`].
    pub fn ln_1p_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.as_bounds() else {
            return Ok(self.clone());
        };
        if hi.is_some_and(|x| *x <= -Decimal::ONE) {
            return Ok(Self::empty());
        }
        let (lower, decoration) = match lo {
            Some(x) if *x > -Decimal::ONE => (
                Some(directed(cx, Floor, |c| Shifted::Ln1p.bound(x, c))?),
                self.decoration(),
            ),
            _ => (None, Decoration::Trv),
        };
        let upper = hi
            .map(|x| directed(cx, Ceiling, |c| Shifted::Ln1p.bound(x, c)))
            .transpose()?;
        Ok(Self::new(lower, upper).weaken(decoration))
    }
}
