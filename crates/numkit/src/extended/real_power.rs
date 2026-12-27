//! Real powers with independent base and exponent. The domain is x > 0
//! or x = 0 and y > 0. A negative base is outside even for integral y.

use super::{
    Ceiling, ConversionError, DecimalArithmetic, DecimalConvert, Decoration, ExtendedInterval,
    Floor, Rounding,
};
#[cfg(feature = "alloc")]
use crate::{Context, Decimal, interval::directed};
use crate::{
    DecimalInterchange,
    interval::{finite, max, min},
};

impl<T: DecimalArithmetic + DecimalConvert> ExtendedInterval<T> {
    /// Select the extreme values of y ln(x) by comparing x to one and y
    /// to zero. A missing base bound represents a missing bound of ln(x),
    /// so the lower limit is x → 0 from above.
    fn real_power(
        &self,
        exponent: &Self,
        zero: &T,
        one: &T,
        mut power: impl FnMut(&T, &T, Rounding) -> Result<T, ConversionError>,
    ) -> Result<Self, ConversionError> {
        if self.is_ill() || exponent.is_ill() {
            return Ok(Self::ill());
        }
        let (Some((a, b)), Some((c, d))) = (self.as_bounds(), exponent.as_bounds()) else {
            return Ok(Self::empty());
        };
        if b.is_some_and(|x| x < zero) {
            return Ok(Self::empty());
        }
        // Zero is in the domain for every exponent only if c > 0.
        let clipped = a.is_none_or(|x| x < zero || (x.is_zero() && c.is_none_or(|y| y <= zero)));
        let cap = if clipped {
            Decoration::Trv
        } else {
            self.decoration.min(exponent.decoration)
        };
        if b.is_some_and(|x| x.is_zero()) {
            return Ok(if d.is_some_and(|y| y <= zero) {
                Self::empty()
            } else {
                // Evaluate constants with exponent one so they also obey
                // the destination's stored exponent limits.
                let z = power(zero, one, Floor)?;
                Self::new(Some(z.clone()), Some(z)).capped(cap)
            });
        }
        let a = a.filter(|x| *x > zero);
        let below = a.is_none_or(|x| x < one);
        let above = b.is_none_or(|x| x > one);
        let mut bound = |r| {
            let lower = r == Floor;
            let mut limit = || lower.then(|| power(zero, one, r)).transpose();
            // Increasing in x for positive y, decreasing for negative y.
            // Increasing in y above one, decreasing below one.
            let (x, y) = if c.is_some_and(|y| y >= zero) {
                if lower {
                    (a, if below { d } else { c })
                } else {
                    (b, if above { d } else { c })
                }
            } else if d.is_some_and(|y| y <= zero) {
                if lower {
                    (b, if above { c } else { d })
                } else {
                    (a, if below { c } else { d })
                }
            } else {
                // Exponents of both signs. When the base also straddles
                // one, compare both candidates unless a limit wins outright.
                let (left, right) = if lower { (d, c) } else { (c, d) };
                if below && above {
                    let (Some(a), Some(b), Some(left), Some(right)) = (a, b, left, right) else {
                        return limit();
                    };
                    let p = power(a, left, r)?;
                    let q = power(b, right, r)?;
                    return Ok(Some(if lower { min(p, q) } else { max(p, q) }));
                }
                if below { (a, left) } else { (b, right) }
            };
            // These constants take precedence over the unbounded side
            // in 1^y or x^0. The positive part of the base is nonempty.
            if x == Some(one) || y.is_some_and(|y| y.is_zero()) {
                return power(one, one, r).map(Some);
            }
            match (x, y) {
                (Some(x), Some(y)) => power(x, y, r).map(Some),
                _ => limit(),
            }
        };
        Ok(Self::new(bound(Floor)?, bound(Ceiling)?).capped(cap))
    }
}

impl<T: DecimalInterchange> ExtendedInterval<T> {
    /// Enclose x^y for independent values x and y using directed power
    /// kernels. Positive bases allow every exponent. Zero admits strictly
    /// positive exponents. Discarding any other pair gives [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// Rejects overflow at a required finite bound or unresolved rounding.
    ///
    /// ```
    /// use numkit::{Bid64, Decoration, ExtendedInterval};
    /// let (zero, one) = (Bid64::ZERO, Bid64::ONE);
    /// let x = ExtendedInterval::new(Some(zero), Some(one));
    /// let y = ExtendedInterval::new(Some(-one), Some(one));
    /// let z = x.try_pow(y)?;
    /// assert_eq!(z.bounds(), Some((Some(zero), None)));
    /// assert_eq!(z.decoration(), Decoration::Trv);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn try_pow(self, exponent: Self) -> Result<Self, ConversionError> {
        self.real_power(&exponent, &T::ZERO, &T::ONE, |x, y, r| {
            finite(x.powr_round(*y, r))
        })
    }
}

#[cfg(feature = "alloc")]
impl ExtendedInterval<Decimal> {
    /// Enclose x^y on positive bases and extend by zero at x = 0 for
    /// strictly positive y. Discarding any pair weakens the decoration
    /// to [`Decoration::Trv`]. Outward rounding of ln(x), multiplication
    /// and the exponential can widen the enclosure.
    ///
    /// # Errors
    ///
    /// Required finite bounds and intermediates must fit the context.
    /// Certified elementary operations can exhaust the working precision.
    pub fn pow_with(&self, exponent: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.real_power(exponent, &Decimal::ZERO, &Decimal::ONE, |x, y, r| {
            // Keep simple exact cases independent of the transcendental
            // budget, particularly for the identity map and its reciprocal.
            if *y == Decimal::ONE {
                return directed(cx, r, |c| c.round(x));
            }
            if *y == -Decimal::ONE {
                return directed(cx, r, |c| c.div(&Decimal::ONE, x));
            }
            if *y == Decimal::from(2) {
                return directed(cx, r, |c| c.mul(x, x));
            }
            if *y == Decimal::new(5, 1) {
                return directed(cx, r, |c| c.sqrt_round(x, r));
            }
            let log_mode = if !y.is_sign_negative() {
                r
            } else if r == Floor {
                Ceiling
            } else {
                Floor
            };
            let log = directed(cx, log_mode, |c| c.ln_certified(x))?;
            let arg = directed(cx, r, |c| c.mul(&log, y))?;
            directed(cx, r, |c| c.exp_certified(&arg))
        })
    }
}
