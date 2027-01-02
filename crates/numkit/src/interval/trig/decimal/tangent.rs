//! Pole decisions and directed tangent ranges on decimal arcs.

use super::{Bounds, GUARD, STEP, directed, limit, sample, split_point, work_context};
use crate::{
    Ball, Context, ConversionError, Decimal, Decoration, ExtendedInterval, Interval,
    Rounding::{Ceiling, Floor},
    Status,
};

/// A hull request can omit the two finite boundaries at a pole.
enum Image {
    /// No pole. The image is a bounded interval.
    Bounded(Bounds),
    /// A pole with a gap between the two outward rays.
    Rays {
        /// Upper bound of the negative-infinity ray.
        left_upper: Decimal,
        /// Lower bound of the positive-infinity ray.
        right_lower: Decimal,
    },
    /// Full range, or the hull of a pole crossing.
    Entire,
}

/// An enclosure containing zero leaves the sign unresolved. No finite
/// decimal can equal an odd multiple of π/2.
fn sign(cosine: &Bounds, cx: &mut Context) -> Result<bool, ConversionError> {
    if cosine.contains_zero() {
        return Err(limit(cx));
    }
    Ok(cosine.lo > Decimal::ZERO)
}

/// The caller has proved width < 4. There are at most two poles, since
/// the distance between the first and third is 2π. Opposite endpoint
/// signs therefore prove exactly one pole. Equal signs allow zero or two.
fn analyze(x: &Bounds, split: bool, cx: &mut Context) -> Result<Image, ConversionError> {
    let left = sample(&x.lo, cx)?;
    let right = if x.is_singleton() {
        left.clone()
    } else {
        sample(&x.hi, cx)?
    };
    let start = sign(&left.1, cx)?;
    let end = sign(&right.1, cx)?;
    if start != end {
        if !split {
            return Ok(Image::Entire);
        }
    } else if directed(cx, Floor, |c| c.sub(&x.hi, &x.lo))? > Decimal::new(31416, 4) {
        // Width strictly above π with equal endpoint cosine signs guarantees two poles.
        return Ok(Image::Entire);
    } else if x.width_with(cx)? > STEP {
        // Use one representable split point on both sides. Verify
        // each actual arc is shorter than π after rounding the split.
        let Some(mid) = split_point(&x.lo, &Decimal::from(2), cx)? else {
            return Err(limit(cx));
        };
        if mid <= x.lo || mid >= x.hi {
            return Err(limit(cx));
        }
        let a = directed(cx, Ceiling, |c| c.sub(&mid, &x.lo))?;
        let b = directed(cx, Ceiling, |c| c.sub(&x.hi, &mid))?;
        if a > STEP || b > STEP {
            return Err(limit(cx));
        }
        let (_, cosine) = sample(&mid, cx)?;
        if sign(&cosine, cx)? != start {
            return Ok(Image::Entire);
        }
    }

    let mut lo = left.0.div_with(&left.1, cx)?.lo;
    let mut hi = right.0.div_with(&right.1, cx)?.hi;
    // On [0, 1], tan(t) >= t. Reflect for negative inputs. This
    // retains the inner endpoint for tiny arguments.
    if x.lo >= Decimal::ZERO && x.lo <= Decimal::ONE && lo < x.lo {
        lo = x.lo.clone();
    }
    if x.hi <= Decimal::ZERO && x.hi >= -Decimal::ONE && hi > x.hi {
        hi = x.hi.clone();
    }
    if start == end {
        Ok(Image::Bounded(Bounds::new(lo, hi)?))
    } else if hi >= lo {
        Ok(Image::Entire)
    } else {
        Ok(Image::Rays {
            left_upper: hi,
            right_lower: lo,
        })
    }
}

/// A downward width of at least four proves more than a whole period.
/// Other inputs need sign certificates before any division by cosine.
fn tangent(x: &Bounds, split: bool, cx: &mut Context) -> Result<Image, ConversionError> {
    if x.lo.is_zero() && x.hi.is_zero() {
        return Ok(Image::Bounded(x.round_with(cx)?));
    }
    let mut probe = Context::DEFAULT.with_rounding(Floor);
    let width = probe.sub(&x.hi, &x.lo);
    if probe.status().contains(Status::OVERFLOW) || width >= Decimal::from(4) {
        return Ok(Image::Entire);
    }
    if !width.is_finite() {
        cx.raise(probe.status());
        return Err(ConversionError::Range);
    }
    let mut work = work_context(cx, GUARD)?;
    let result = analyze(x, split, &mut work);
    cx.raise(work.status());
    match result? {
        Image::Bounded(b) => Ok(Image::Bounded(b.round_with(cx)?)),
        Image::Rays {
            left_upper,
            right_lower,
        } => {
            let hi = directed(cx, Ceiling, |c| c.round(&left_upper))?;
            let lo = directed(cx, Floor, |c| c.round(&right_lower))?;
            if hi >= lo {
                Ok(Image::Entire)
            } else {
                Ok(Image::Rays {
                    left_upper: hi,
                    right_lower: lo,
                })
            }
        }
        Image::Entire => Ok(Image::Entire),
    }
}

impl Interval<Decimal> {
    /// Enclose tangent in radians on a pole-free interval.
    ///
    /// # Errors
    ///
    /// A proved pole returns [`ConversionError::Invalid`]. An unresolved
    /// cosine sign or a work limit returns [`ConversionError::Range`]
    /// with [`Status::INSUFFICIENT_STORAGE`]. The same reduction limits
    /// as [`Self::sin_cos_with`] apply and both final endpoints must fit.
    pub fn tan_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        match tangent(self, false, cx)? {
            Image::Bounded(b) => Ok(b),
            _ => Err(ConversionError::Invalid),
        }
    }
}

impl Ball<Decimal> {
    /// Enclose tangent over the exact input endpoints. Rounding the
    /// input to the output precision could cross a nearby pole.
    ///
    /// # Errors
    ///
    /// Propagates [`Interval::tan_with`] and ball conversion errors.
    /// Both exact endpoints must fit the library's arithmetic limits.
    pub fn tan_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        if self.is_singleton() && self.center().is_zero() {
            return Self::new(cx.round(self.center()), cx.round(&Decimal::ZERO));
        }
        if *self.radius() >= Decimal::from(2) {
            return Err(ConversionError::Invalid);
        }
        let mut exact = Context::UNLIMITED;
        let input = self.interval_with(&mut exact);
        cx.raise(exact.status());
        let x = input?;
        if exact.status().contains(Status::INEXACT) {
            return Err(limit(cx));
        }
        Self::from_interval_with(x.tan_with(cx)?, cx)
    }
}

impl ExtendedInterval<Decimal> {
    /// Enclose tangent in radians. A proved pole gives the entire
    /// interval with [`Decoration::Trv`]. Use [`Self::tan_split_with`]
    /// to retain a possible gap between rays.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] for unresolved signs, exceeded
    /// work limits or unrepresentable finite endpoints.
    pub fn tan_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Ok(self.tangent_image(false, cx)?.0)
    }

    /// Enclose tangent as one or two ordered intervals. Both rays have
    /// [`Decoration::Trv`]. Overlapping or touching rays merge.
    ///
    /// ```
    /// use numkit::{Context, Decimal, ExtendedInterval};
    /// let x = ExtendedInterval::new(Some(Decimal::ONE), Some(Decimal::from(2)));
    /// let (left, right) = x.tan_split_with(&mut Context::new(5)?)?;
    /// assert!(left.contains(Decimal::from(-3)));
    /// assert!(right.is_some_and(|r| r.contains(Decimal::from(2))));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The limits of [`Self::tan_with`] apply. Both finite ray boundaries
    /// must also fit the caller's exponent range.
    pub fn tan_split_with(
        &self,
        cx: &mut Context,
    ) -> Result<(Self, Option<Self>), ConversionError> {
        self.tangent_image(true, cx)
    }

    /// Preserve the input decoration off poles and propagate empty or NaI.
    fn tangent_image(
        &self,
        split: bool,
        cx: &mut Context,
    ) -> Result<(Self, Option<Self>), ConversionError> {
        let Some(ends) = self.as_bounds() else {
            return Ok((self.clone(), None));
        };
        let entire = Self::entire().weaken(Decoration::Trv);
        let (Some(lo), Some(hi)) = ends else {
            return Ok((entire, None));
        };
        let x = Bounds::new(lo.clone(), hi.clone())?;
        match tangent(&x, split, cx)? {
            Image::Bounded(b) => Ok((Self::from(b).weaken(self.decoration()), None)),
            Image::Rays {
                left_upper,
                right_lower,
            } => {
                let left = Self::new(None, Some(left_upper)).weaken(Decoration::Trv);
                let right = Self::new(Some(right_lower), None).weaken(Decoration::Trv);
                Ok((left, Some(right)))
            }
            Image::Entire => Ok((entire, None)),
        }
    }
}
