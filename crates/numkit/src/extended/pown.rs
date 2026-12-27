//! Integer powers on decorated sets. Select the required finite bounds
//! before taking a reciprocal or multiplying anything.

use super::{
    Ceiling, ConversionError, DecimalArithmetic, DecimalConvert, Decoration, ExtendedInterval,
    Floor, IntervalEndpoint, Rounding,
};
use crate::{Bid32, interval::reciprocal};
#[cfg(feature = "alloc")]
use crate::{Context, Decimal, interval::directed};

impl<T: DecimalArithmetic + DecimalConvert> ExtendedInterval<T> {
    /// Select the base for each extremum. For even powers, first select
    /// the smallest and largest magnitude, keeping the original signs to
    /// avoid an unrepresentable absolute value at a signed minimum.
    fn integer_image(
        &self,
        n: i32,
        zero: T,
        mut finite: impl FnMut(&T, i32, Rounding) -> Result<T, ConversionError>,
    ) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.as_bounds() else {
            return Ok(self.clone());
        };
        if n == 0 {
            // Even 0^0 is one here. The endpoint grid may not contain one.
            let (a, b) = (finite(&zero, n, Floor)?, finite(&zero, n, Ceiling)?);
            return Ok(Self::new(Some(a), Some(b)).capped(self.decoration));
        }
        let odd = n & 1 != 0;
        let mut decoration = self.decoration;
        if n < 0 && self.contains(zero.clone()) {
            let below = lo.is_none_or(|x| x < &zero);
            let above = hi.is_none_or(|x| x > &zero);
            if !below && !above {
                return Ok(Self::empty());
            }
            if odd && below && above {
                return Ok(Self::entire().capped(Decoration::Trv));
            }
            decoration = Decoration::Trv;
        }
        let (a, b) = if odd {
            (lo, hi)
        } else {
            let near = lo
                .filter(|x| *x > &zero)
                .or_else(|| hi.filter(|x| *x < &zero))
                .unwrap_or(&zero);
            let far = lo
                .zip(hi)
                .map(|(a, b)| if a.total_cmp_abs(b).is_gt() { a } else { b });
            (Some(near), far)
        };
        // Negative powers reverse the order on each side. At zero a
        // nonempty one-sided domain is unbounded, at infinity it tends to zero.
        let (a, b) = if n < 0 { (b, a) } else { (a, b) };
        let mut bound = |x: Option<&T>, r| match x {
            // Evaluate the zero limit as the identity to apply the endpoint grid.
            None if n < 0 => finite(&zero, 1, r).map(Some),
            None => Ok(None),
            Some(x) if n < 0 && x.is_zero() => Ok(None),
            Some(x) => finite(x, n, r).map(Some),
        };
        Ok(Self::new(bound(a, Floor)?, bound(b, Ceiling)?).capped(decoration))
    }
}

/// Negating a bound reverses its direction.
fn reverse(r: Rounding) -> Rounding {
    if r == Floor { Ceiling } else { Floor }
}

/// The reciprocal of a negative endpoint must be rounded in the
/// opposite direction before raising it to an even power.
fn reciprocal_mode<T: DecimalArithmetic>(x: &T, n: i32, r: Rounding) -> Rounding {
    if x.is_sign_negative() && n & 1 == 0 {
        reverse(r)
    } else {
        r
    }
}

/// Bound a positive integer power in at most 31 squarings. For a negative
/// result the odd factor carries the sign from the first bit onward, so
/// all squares must round the magnitude in the opposite direction.
fn by_squaring<T: DecimalArithmetic>(
    mut x: T,
    mut n: u32,
    r: Rounding,
    mut multiply: impl FnMut(&T, &T, Rounding) -> Result<T, ConversionError>,
) -> Result<T, ConversionError> {
    let magnitude = if x.is_sign_negative() && n & 1 != 0 {
        reverse(r)
    } else {
        r
    };
    let mut product = None;
    while n > 1 {
        if n & 1 != 0 {
            product = Some(match product {
                Some(y) => multiply(&y, &x, r)?,
                None => x.clone(),
            });
        }
        x = multiply(&x, &x, magnitude)?;
        n >>= 1;
    }
    match product {
        Some(y) => multiply(&y, &x, r),
        None => Ok(x),
    }
}

impl<T: IntervalEndpoint> ExtendedInterval<T> {
    /// Enclose integer powers, with the zeroth power defined as one.
    /// Negative exponents exclude zero and give the hull over the rest
    /// of the domain, weakening the decoration to [`Decoration::Trv`]
    /// if zero was present. Repeated directed products can widen the result.
    ///
    /// # Errors
    ///
    /// A required finite bound or an intermediate product can overflow.
    ///
    /// ```
    /// use numkit::{Decoration, ExtendedInterval, Fixed64};
    /// let f = Fixed64::<2>::from_raw;
    /// let x = ExtendedInterval::new(Some(f(-200)), Some(f(100)));
    /// let y = x.try_pown(-2)?;
    /// assert_eq!(y.bounds(), Some((Some(f(25)), None)));
    /// assert_eq!(y.decoration(), Decoration::Trv);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn try_pown(self, n: i32) -> Result<Self, ConversionError> {
        self.integer_image(n, T::ORIGIN, |x, n, r| {
            if n == 0 {
                return T::try_from_rounded(&Bid32::ONE, r);
            }
            let base = if n < 0 {
                reciprocal(*x, reciprocal_mode(x, n, r))?
            } else {
                *x
            };
            by_squaring(base, n.unsigned_abs(), r, |a, b, mode| {
                a.product_bound(*b, None, mode)
            })
        })
    }
}

#[cfg(feature = "alloc")]
impl ExtendedInterval<Decimal> {
    /// Enclose integer powers with a directed reciprocal for negative
    /// exponents and directed rounding at every product. Excluding zero
    /// for a negative power weakens the decoration to [`Decoration::Trv`].
    /// The zeroth power is one, including at zero.
    ///
    /// # Errors
    ///
    /// Required finite bounds and intermediate results must fit the context.
    pub fn powi_with(&self, n: i32, cx: &mut Context) -> Result<Self, ConversionError> {
        self.integer_image(n, Decimal::ZERO, |x, n, r| {
            match n {
                0 => return directed(cx, r, |c| c.round(&Decimal::ONE)),
                1 => return directed(cx, r, |c| c.round(x)),
                _ => {}
            }
            let base = if n < 0 {
                directed(cx, reciprocal_mode(x, n, r), |c| c.div(&Decimal::ONE, x))?
            } else {
                x.clone()
            };
            by_squaring(base, n.unsigned_abs(), r, |a, b, mode| {
                directed(cx, mode, |c| c.mul(a, b))
            })
        })
    }
}
