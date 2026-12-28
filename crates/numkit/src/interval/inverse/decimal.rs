//! Directed inverse hyperbolic functions of decimal intervals.

mod reverse_cosh;

use crate::{
    Ball, Context, ConversionError, Decimal, Decoration, ExtendedInterval, Interval, Rounding,
    Rounding::{Ceiling, Floor},
    interval::directed,
    math::MATH_PLACES,
};

/// Only the two outward directions enter this module.
fn opposite(mode: Rounding) -> Rounding {
    if mode == Floor { Ceiling } else { Floor }
}

/// Work in the same direction over the full exponent range. The caller
/// still receives all conditions, including on a failed certification.
fn guarded(cx: &mut Context, extra: usize, f: impl FnOnce(&mut Context) -> Decimal) -> Decimal {
    let p = cx.precision() + extra;
    if cx.exact || p > MATH_PLACES {
        return cx.limit();
    }
    let mut work = Context {
        p,
        rounding: cx.rounding,
        ..Context::DEFAULT
    };
    let y = f(&mut work);
    cx.raise(work.status());
    cx.round(&y)
}

/// Both functions are increasing and odd.
enum Odd {
    /// Inverse hyperbolic sine on the real line.
    Asinh,
    /// Inverse hyperbolic tangent on the open interval (−1, 1).
    Atanh,
}

impl Odd {
    /// Reflect the direction as well as the result at negative inputs.
    fn bound(
        &self,
        x: &Decimal,
        mode: Rounding,
        cx: &mut Context,
    ) -> Result<Decimal, ConversionError> {
        let negative = x.is_sign_negative();
        let mode = if negative { opposite(mode) } else { mode };
        let y = directed(cx, mode, |c| self.positive(&x.abs(), c))?;
        Ok(if negative { -y } else { y })
    }

    /// Enclose a nonnegative argument, preserving the small correction
    /// even when forming 1 + a would discard every significant digit of a.
    fn positive(&self, a: &Decimal, cx: &mut Context) -> Decimal {
        if a.is_zero() {
            return cx.round(a);
        }
        if cx.exact {
            return cx.limit();
        }
        if a.adjusted() < -(cx.precision() as i64) - 1 {
            return match (self, cx.rounding) {
                (Self::Asinh, Floor) => cx.fma(&-a, a, a),
                (Self::Atanh, Ceiling) => cx.fma(a, a, a),
                _ => cx.round(a),
            };
        }

        // After the tiny case this adjustment is bounded by p + 1.
        let extra = 24 + a.adjusted().min(0).unsigned_abs() as usize;
        guarded(cx, extra, |c| match self {
            Self::Asinh => asinh(a, c),
            Self::Atanh => atanh(a, c),
        })
    }
}

/// Avoid squaring large inputs. Both occurrences of a in the scaled
/// formula use the same exact operand, including in the decreasing term.
fn asinh(a: &Decimal, c: &mut Context) -> Decimal {
    let one = Decimal::ONE;
    if a < &one {
        let square = c.fma(a, a, &one);
        let root = c.sqrt_round(&square, c.rounding);
        let sum = c.add(a, &root);
        return c.ln_certified(&sum);
    }
    let r = c.div(&one, a);
    let square = c.fma(&r, &r, &one);
    let root = c.sqrt_round(&square, c.rounding);
    let sum = c.add(&one, &root);
    let main = c.ln_certified(a);
    let correction = c.ln_certified(&sum);
    c.add(&main, &correction)
}

/// The denominator of (1 + a)/(1 - a) needs the opposite direction.
/// Subtract the original input from one before any rounding near a pole.
fn atanh(a: &Decimal, c: &mut Context) -> Decimal {
    let mode = c.rounding;
    c.rounding = opposite(mode);
    let denominator = c.sub(&Decimal::ONE, a);
    c.rounding = mode;
    let numerator = c.add(&Decimal::ONE, a);
    let ratio = c.div(&numerator, &denominator);
    let log = c.ln_certified(&ratio);
    c.div(&log, &Decimal::from(2))
}

/// acosh(x) = 2 asinh(sqrt((x - 1)/2)). Every step is increasing.
/// Preserve the distance from one before taking the directed root.
fn acosh(x: &Decimal, cx: &mut Context) -> Decimal {
    if *x == Decimal::ONE {
        return cx.round(&Decimal::ZERO);
    }
    guarded(cx, 12, |c| {
        let gap = c.sub(x, &Decimal::ONE);
        let half = c.div(&gap, &Decimal::from(2));
        let root = c.sqrt_round(&half, c.rounding);
        if !root.is_finite() {
            return root;
        }
        let y = Odd::Asinh.positive(&root, c);
        c.add(&y, &y)
    })
}

impl Interval<Decimal> {
    /// Enclose the inverse hyperbolic sine of a finite decimal interval.
    /// Both signs of zero are preserved. Working and final conditions
    /// accumulate in the supplied context without changing its settings.
    ///
    /// # Errors
    ///
    /// Overflow or exhausted working precision returns [`ConversionError::Range`].
    /// An exact context accepts only zero arguments.
    pub fn asinh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::new(
            Odd::Asinh.bound(&self.lo, Floor, cx)?,
            Odd::Asinh.bound(&self.hi, Ceiling, cx)?,
        )
    }

    /// Enclose the inverse hyperbolic cosine on `[1, +∞)`.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Interval};
    /// let x = Interval::new(Decimal::ONE, Decimal::from(3))?;
    /// let y = x.acosh_with(&mut Context::new(5)?)?;
    /// assert_eq!(y.into_bounds(), (Decimal::ZERO, Decimal::new(17628, 4)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects any part below one before updating the context. Overflow
    /// or exhausted precision returns [`ConversionError::Range`]. An exact
    /// context accepts only the singleton one.
    pub fn acosh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        if self.lo < Decimal::ONE {
            return Err(ConversionError::Invalid);
        }
        Self::new(
            directed(cx, Floor, |c| acosh(&self.lo, c))?,
            directed(cx, Ceiling, |c| acosh(&self.hi, c))?,
        )
    }

    /// Enclose the inverse hyperbolic tangent strictly between −1 and 1.
    ///
    /// # Errors
    ///
    /// Rejects any part outside the open domain before updating the
    /// context. Other limits are those of [`Self::asinh_with`].
    pub fn atanh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        if self.lo <= -Decimal::ONE || self.hi >= Decimal::ONE {
            return Err(ConversionError::Invalid);
        }
        Self::new(
            Odd::Atanh.bound(&self.lo, Floor, cx)?,
            Odd::Atanh.bound(&self.hi, Ceiling, cx)?,
        )
    }
}

impl Ball<Decimal> {
    /// Enclose the inverse hyperbolic sine of the outward input interval.
    ///
    /// # Errors
    ///
    /// Propagates [`Interval::asinh_with`] and ball conversion errors.
    pub fn asinh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        // Recentering [-0, +0] would lose the sign of a negative zero.
        if self.is_singleton() && self.center().is_zero() {
            return Self::new(cx.round(self.center()), cx.round(&Decimal::ZERO));
        }
        Self::from_interval_with(self.interval_with(cx)?.asinh_with(cx)?, cx)
    }

    /// Enclose the inverse hyperbolic cosine, including midpoint error.
    ///
    /// # Errors
    ///
    /// The outward input interval must have lower endpoint at least one.
    /// Propagates [`Interval::acosh_with`] and ball conversion errors.
    pub fn acosh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::from_interval_with(self.interval_with(cx)?.acosh_with(cx)?, cx)
    }

    /// Enclose the inverse hyperbolic tangent, including midpoint error.
    ///
    /// # Errors
    ///
    /// The outward input interval must be strictly inside `(-1, 1)`.
    /// Propagates [`Interval::atanh_with`] and ball conversion errors.
    pub fn atanh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        // Recentering [-0, +0] would lose the sign of a negative zero.
        if self.is_singleton() && self.center().is_zero() {
            return Self::new(cx.round(self.center()), cx.round(&Decimal::ZERO));
        }
        Self::from_interval_with(self.interval_with(cx)?.atanh_with(cx)?, cx)
    }
}

impl ExtendedInterval<Decimal> {
    /// Enclose the inverse hyperbolic sine. Each unbounded side stays
    /// unbounded and the input decoration is retained.
    ///
    /// # Errors
    ///
    /// Required finite bounds have the limits of [`Interval::asinh_with`].
    pub fn asinh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.as_bounds() else {
            return Ok(self.clone());
        };
        let lower = lo.map(|x| Odd::Asinh.bound(x, Floor, cx)).transpose()?;
        let upper = hi.map(|x| Odd::Asinh.bound(x, Ceiling, cx)).transpose()?;
        Ok(Self::new(lower, upper).weaken(self.decoration()))
    }

    /// Enclose the inverse hyperbolic cosine on the part at or above
    /// one. Keeping only the point one gives the singleton zero.
    ///
    /// # Errors
    ///
    /// Required finite bounds have the limits of [`Interval::acosh_with`].
    pub fn acosh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.as_bounds() else {
            return Ok(self.clone());
        };
        if hi.is_some_and(|x| *x < Decimal::ONE) {
            return Ok(Self::empty());
        }
        let (lower, decoration) = match lo {
            Some(x) if *x >= Decimal::ONE => {
                (directed(cx, Floor, |c| acosh(x, c))?, self.decoration())
            }
            _ => (cx.round(&Decimal::ZERO), Decoration::Trv),
        };
        let upper = hi
            .map(|x| directed(cx, Ceiling, |c| acosh(x, c)))
            .transpose()?;
        Ok(Self::new(Some(lower), upper).weaken(decoration))
    }

    /// Enclose the inverse hyperbolic tangent on (−1, 1).
    /// Approaching either pole gives a missing bound. An input
    /// with both valid and invalid points gives [`Decoration::Trv`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, Decoration, ExtendedInterval};
    /// let x = ExtendedInterval::new(Some(-Decimal::ONE), Some(Decimal::ZERO));
    /// let y = x.atanh_with(&mut Context::new(5)?)?;
    /// assert_eq!(y.decoration(), Decoration::Trv);
    /// assert_eq!(y.into_bounds(), Some((None, Some(Decimal::ZERO))));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Required finite bounds have the limits of [`Interval::atanh_with`].
    pub fn atanh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.as_bounds() else {
            return Ok(self.clone());
        };
        if hi.is_some_and(|x| *x <= -Decimal::ONE) || lo.is_some_and(|x| *x >= Decimal::ONE) {
            return Ok(Self::empty());
        }
        let lower = lo
            .filter(|x| **x > -Decimal::ONE)
            .map(|x| Odd::Atanh.bound(x, Floor, cx))
            .transpose()?;
        let upper = hi
            .filter(|x| **x < Decimal::ONE)
            .map(|x| Odd::Atanh.bound(x, Ceiling, cx))
            .transpose()?;
        let decoration = if lower.is_none() || upper.is_none() {
            Decoration::Trv
        } else {
            self.decoration()
        };
        Ok(Self::new(lower, upper).weaken(decoration))
    }
}
