//! Context-directed arithmetic for extended decimal intervals.

use super::{Ceiling, ConversionError, Decoration, ExtendedInterval, Floor, Rounding};
use crate::{Context, Decimal, interval::directed};

/// The finite boundary calculation is unnecessary if either side is unbounded.
fn boundary(
    a: Option<&Decimal>,
    b: Option<&Decimal>,
    cx: &mut Context,
    mode: Rounding,
    subtract: bool,
) -> Result<Option<Decimal>, ConversionError> {
    a.zip(b)
        .map(|(x, y)| {
            directed(
                cx,
                mode,
                |c| if subtract { c.sub(x, y) } else { c.add(x, y) },
            )
        })
        .transpose()
}

/// Decimal operations use the caller's precision and exponent range,
/// round finite bounds outward and accumulate status flags. Missing
/// endpoints represent unbounded sides. Even the endpoint of a ray
/// must fit when it is finite.
///
/// ```
/// use numkit::{Context, Decimal, Decoration, ExtendedInterval};
/// let x = ExtendedInterval::new(None, Some(Decimal::from(2)));
/// let mut cx = Context::new(4)?;
/// let y = x.sqrt_with(&mut cx)?;
/// assert_eq!(y.decoration(), Decoration::Trv);
/// assert_eq!(y.into_bounds(), Some((Some(Decimal::ZERO), Some(Decimal::new(1415,3)))));
/// # Ok::<(),Box<dyn std::error::Error>>(())
/// ```
impl ExtendedInterval<Decimal> {
    /// Combine matching endpoints for a sum, opposite ones for a difference.
    fn combine(
        &self,
        other: &Self,
        cx: &mut Context,
        subtract: bool,
    ) -> Result<Self, ConversionError> {
        if self.is_ill() || other.is_ill() {
            return Ok(Self::ill());
        }
        let (Some((a, b)), Some((c, d))) = (self.as_bounds(), other.as_bounds()) else {
            return Ok(Self::empty());
        };
        let (lo, hi) = if subtract { (d, c) } else { (c, d) };
        Ok(Self::new(
            boundary(a, lo, cx, Floor, subtract)?,
            boundary(b, hi, cx, Ceiling, subtract)?,
        )
        .capped(self.decoration.min(other.decoration)))
    }

    /// Enclose all pairwise sums.
    ///
    /// # Errors
    ///
    /// Returns an error if a required finite bound cannot be represented.
    pub fn add_with(&self, other: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.combine(other, cx, false)
    }

    /// Enclose all pairwise differences.
    ///
    /// # Errors
    ///
    /// Returns an error if a required finite bound cannot be represented.
    pub fn sub_with(&self, other: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.combine(other, cx, true)
    }

    /// Enclose square roots over the nonnegative part. Clipping negative
    /// values weakens the decoration to [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// A finite square root must be representable at the supplied precision.
    pub fn sqrt_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.as_bounds() else {
            return Ok(self.clone());
        };
        if hi.is_some_and(|h| *h < Decimal::ZERO) {
            return Ok(Self::empty());
        }
        let (lower, decoration) = match lo {
            Some(x) if *x >= Decimal::ZERO => (
                directed(cx, Floor, |c| c.sqrt_round(x, Floor))?,
                self.decoration,
            ),
            _ => (Decimal::ZERO, Decoration::Trv),
        };
        let upper = hi
            .map(|x| directed(cx, Ceiling, |c| c.sqrt_round(x, Ceiling)))
            .transpose()?;
        Ok(Self::new(Some(lower), upper).capped(decoration))
    }

    /// Enclose the exponential. An unbounded lower side maps to the
    /// limiting value zero in the closed result.
    ///
    /// # Errors
    ///
    /// A finite endpoint can overflow or exhaust the working precision
    /// of [`Context::exp_certified`].
    pub fn exp_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.exponential(cx, Context::exp_certified)
    }

    /// Enclose two raised to each value. A missing lower endpoint
    /// gives zero as the closed lower limit. The upper end can be unbounded.
    ///
    /// # Errors
    ///
    /// Finite endpoints have the limits of [`crate::Interval::exp2_with`].
    pub fn exp2_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.exponential(cx, Context::exp2_bound)
    }

    /// Enclose ten raised to each value. A missing lower endpoint gives
    /// zero as the closed lower bound. Fractional arguments use outward
    /// estimates of x·ln(10) followed by [`Context::exp_certified`].
    ///
    /// # Errors
    ///
    /// Rejects finite overflow or exhaustion of the working precision.
    ///
    /// # Examples
    ///
    /// ```
    /// use numkit::{Context, Decimal, Decoration, ExtendedInterval};
    /// let x = ExtendedInterval::new(None, Some(Decimal::new(5, 1)));
    /// let mut cx = Context::new(4)?;
    /// let y = x.exp10_with(&mut cx)?;
    /// assert_eq!(y.decoration(), Decoration::Dac);
    /// assert_eq!(y.into_bounds(), Some((Some(Decimal::ZERO), Some(Decimal::new(3163, 3)))));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn exp10_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.exponential(cx, Context::exp10_bound)
    }

    /// All three exponentials increase with limits zero and positive infinity.
    fn exponential(
        &self,
        cx: &mut Context,
        evaluate: fn(&mut Context, &Decimal) -> Decimal,
    ) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.as_bounds() else {
            return Ok(self.clone());
        };
        let lower = match lo {
            Some(x) => directed(cx, Floor, |c| evaluate(c, x))?,
            None => cx.round(&Decimal::ZERO),
        };
        let upper = hi
            .map(|x| directed(cx, Ceiling, |c| evaluate(c, x)))
            .transpose()?;
        Ok(Self::new(Some(lower), upper).capped(self.decoration))
    }

    /// Enclose the natural logarithm over the strictly positive part.
    /// An interval with both positive and nonpositive elements maps to
    /// a result unbounded below with decoration [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// A finite endpoint can overflow or exhaust the working precision
    /// of [`Context::ln_certified`].
    pub fn ln_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.as_bounds() else {
            return Ok(self.clone());
        };
        if hi.is_some_and(|h| *h <= Decimal::ZERO) {
            return Ok(Self::empty());
        }
        let (lower, decoration) = match lo {
            Some(x) if *x > Decimal::ZERO => (
                Some(directed(cx, Floor, |c| c.ln_certified(x))?),
                self.decoration,
            ),
            _ => (None, Decoration::Trv),
        };
        let upper = hi
            .map(|x| directed(cx, Ceiling, |c| c.ln_certified(x)))
            .transpose()?;
        Ok(Self::new(lower, upper).capped(decoration))
    }
}

impl ExtendedInterval<Decimal> {
    /// Enclose products of two independent variables. Zero times any
    /// nonempty set is zero, including when one or both bounds are missing.
    ///
    /// # Errors
    ///
    /// A required finite product bound must fit the supplied context.
    pub fn mul_with(&self, other: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        if self.is_ill() || other.is_ill() {
            return Ok(Self::ill());
        }
        let (Some(x), Some(y)) = (self.as_bounds(), other.as_bounds()) else {
            return Ok(Self::empty());
        };
        let mut bound = |mode| {
            super::arithmetic::product_extremum(x, y, &Decimal::ZERO, mode, |a, b| match (a, b) {
                (Some(a), Some(b)) => directed(cx, mode, |c| c.mul(a, b)).map(Some),
                (Some(z), None) | (None, Some(z)) if z.is_zero() => {
                    Ok(Some(cx.round(&Decimal::ZERO)))
                }
                _ => Ok(None),
            })
        };
        Ok(Self::new(bound(Floor)?, bound(Ceiling)?).capped(self.decoration.min(other.decoration)))
    }

    /// Enclose `self * other + addend` for three independent operands.
    /// Round each finite sum outward once. The product alone need not
    /// fit the context. A zero product leaves only the addend to round.
    ///
    /// # Errors
    ///
    /// A required finite bound must fit the context and its work budget.
    ///
    /// ```
    /// use numkit::{Context, Decimal, ExtendedInterval as I};
    /// let point = |n: i32| I::new(Some(Decimal::from(n)), Some(Decimal::from(n)));
    /// let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    /// // 999 × 2 exceeds the exponent range, but the final sum fits.
    /// let y = point(999).mul_add_with(&point(2), &point(-1997), &mut cx)?;
    /// assert_eq!(y, point(1));
    /// assert!(cx.status().is_empty());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn mul_add_with(
        &self,
        other: &Self,
        addend: &Self,
        cx: &mut Context,
    ) -> Result<Self, ConversionError> {
        if self.is_ill() || other.is_ill() || addend.is_ill() {
            return Ok(Self::ill());
        }
        let (Some(x), Some(y), Some((lo, hi))) =
            (self.as_bounds(), other.as_bounds(), addend.as_bounds())
        else {
            return Ok(Self::empty());
        };
        let mut bound = |z: Option<&Decimal>, mode| {
            let Some(z) = z else { return Ok(None) };
            // When both factors straddle zero, compare the two exact products
            // before adding z. Adding to the losing candidate could overflow
            // in the opposite direction even when the selected sum fits.
            let p = super::arithmetic::product_extremum(x, y, &Decimal::ZERO, mode, |a, b| {
                Ok(match (a, b) {
                    (Some(a), Some(b)) => Some(cx.product(a, b)),
                    (Some(t), None) | (None, Some(t)) if t.is_zero() => Some(Decimal::ZERO),
                    _ => None,
                })
            })?;
            p.map(|p| {
                directed(cx, mode, |c| {
                    if p.is_zero() {
                        c.round(z)
                    } else {
                        c.add(&p, z)
                    }
                })
            })
            .transpose()
        };
        Ok(Self::new(bound(lo, Floor)?, bound(hi, Ceiling)?)
            .capped(self.decoration.min(other.decoration).min(addend.decoration)))
    }

    /// Enclose the square of one variable. Crossing zero gives a zero
    /// lower bound, even on an unbounded interval.
    ///
    /// # Errors
    ///
    /// A required finite square bound must fit the supplied context.
    pub fn square_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.as_bounds() else {
            return Ok(self.clone());
        };
        let near = lo
            .filter(|x| **x > Decimal::ZERO)
            .or_else(|| hi.filter(|x| **x < Decimal::ZERO));
        let lower = match near {
            Some(x) => directed(cx, Floor, |c| c.mul(x, x))?,
            None => cx.round(&Decimal::ZERO),
        };
        let upper = match (lo, hi) {
            (Some(a), Some(b)) => {
                let far = if a.total_cmp_abs(b).is_gt() { a } else { b };
                Some(directed(cx, Ceiling, |c| c.mul(far, far))?)
            }
            _ => None,
        };
        Ok(Self::new(Some(lower), upper).capped(self.decoration))
    }
}
