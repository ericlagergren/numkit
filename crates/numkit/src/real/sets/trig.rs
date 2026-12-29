//! Circular and hyperbolic ranges for measurements. A point enclosure at each endpoint
//! suffices only after accounting for interior extrema and poles.

use super::{PartialRange, RealSet, SetImage};
use crate::{
    Ball, FloatContext,
    real::{
        Bounds, Limits, RealEndpoint, RealError, Unary,
        adaptive::Meter,
        series::{self, Inverse},
    },
};

impl<T: RealEndpoint> RealSet<T> {
    /// Enclose sine in radians over the whole measurement, including interior extrema.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision, unrepresentable bounds or failed argument reduction.
    pub fn sin_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        self.circular(precision, false)
    }

    /// Enclose cosine in radians over the whole measurement, including interior extrema.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision, unrepresentable bounds or failed argument reduction.
    pub fn cos_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        self.circular(precision, true)
    }

    /// Enclose the sine, or the cosine if `cosine`.
    fn circular(&self, precision: usize, cosine: bool) -> Result<SetImage<T>, RealError> {
        let mut cx = T::Context::new(precision).map_err(|_| RealError::Limit)?;
        let Some(x) = self.bounds(&mut cx)? else {
            return Ok(SetImage::Empty);
        };
        let unit = Bounds::new(-T::ONE, T::ONE)?;
        let mut meter = Meter::new(Limits::new(precision));
        if x.is_singleton() {
            let (sin, cos) = series::sin_cos(&x, &mut cx, &mut meter)?;
            return clipped(if cosine { cos } else { sin }, unit);
        }
        let width = x.width_with(&mut cx)?;
        // Each arc must be shorter than π. A nearly full turn or more
        // can always use the codomain, even outside the reduction limit.
        // 201/64 is below π and exact in both radices.
        let arc_limit = T::from(3.140625);
        if width > T::from(6.28125) {
            return Ok(SetImage::Defined(unit));
        }
        let (lo, hi) = x.into_bounds();
        let a = Bounds::singleton(lo)?;
        let b = Bounds::singleton(hi)?;
        // The exact midpoint halves the width. Enclose it before evaluating
        // either arc, even when it falls between representable values.
        let midpoint = if width > arc_limit {
            let sum = a.add_with(&b, &mut cx)?;
            Some(sum.div_with(&Bounds::singleton(T::from(2))?, &mut cx)?)
        } else {
            None
        };
        let mut sample = |angle: &Bounds<T>| -> Result<Sample<T>, RealError> {
            let (sin, cos) = series::sin_cos(angle, &mut cx, &mut meter)?;
            let (value, slope) = if cosine {
                (cos, sin.try_neg()?)
            } else {
                (sin, cos)
            };
            Ok(Sample { value, slope })
        };
        let left = sample(&a)?;
        let range = if let Some(mid) = midpoint {
            let m = sample(&mid)?;
            arc(&left, &m)?.hull(arc(&m, &sample(&b)?)?)
        } else {
            arc(&left, &sample(&b)?)?
        };
        clipped(range, unit)
    }

    /// Enclose tangent in radians, preserving two rays across a pole.
    /// A full period covers all real values and at least one pole.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Unresolved`] if endpoint rounding obscures a
    /// pole or the period test is inconclusive. Also rejects invalid
    /// precision, unrepresentable bounds or failed argument reduction.
    pub fn tan_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        let mut cx = T::Context::new(precision).map_err(|_| RealError::Limit)?;
        let mut meter = Meter::new(Limits::new(precision));
        // Measure the original span before rounding the endpoints. Even
        // a ball centered far outside the reduction limit can cover a period.
        let width = match self {
            Self::Empty => return Ok(SetImage::Empty),
            Self::Interval(x) => {
                let (l, h) = x.as_bounds();
                Bounds::singleton(h.clone())?.sub_with(&Bounds::singleton(l.clone())?, &mut cx)?
            }
            Self::Ball(x) => {
                let r = Bounds::singleton(x.radius().clone())?;
                r.add_with(&r, &mut cx)?
            }
        };
        if whole_period(&width, &mut cx, &mut meter)? {
            return Ok(SetImage::Partial(PartialRange::Entire));
        }
        // Enclose each original endpoint separately. The two outer bounds
        // alone could straddle a pole absent from the measurement.
        let (a, b) = match self {
            Self::Empty => return Ok(SetImage::Empty),
            Self::Interval(x) => {
                let (l, h) = x.as_bounds();
                (
                    Bounds::singleton(l.clone())?.round_with(&mut cx)?,
                    Bounds::singleton(h.clone())?.round_with(&mut cx)?,
                )
            }
            Self::Ball(x) => {
                let c = Bounds::singleton(x.center().clone())?;
                let r = Bounds::singleton(x.radius().clone())?;
                (c.sub_with(&r, &mut cx)?, c.add_with(&r, &mut cx)?)
            }
        };
        // On an arc shorter than π a change of cosine sign is necessary
        // and sufficient for exactly one pole. Finite endpoints are
        // rational, so neither can equal an odd multiple of π/2.
        let mut endpoint = |x: &Bounds<T>| -> Result<_, RealError> {
            let (sin, cos) = series::sin_cos(x, &mut cx, &mut meter)?;
            if cos.contains_zero() {
                return Err(RealError::Unresolved);
            }
            Ok((sin.div_with(&cos, &mut cx)?, cos.as_bounds().0 > &T::ZERO))
        };
        let (left, positive) = endpoint(&a)?;
        if a == b && !a.contains_zero() {
            // The shared enclosure contains both endpoints. The cosine
            // test above excludes poles throughout this whole enclosure.
            return Ok(SetImage::Defined(left));
        }
        let (right, other_positive) = endpoint(&b)?;
        // Tangent increases on each branch. At a pole the left
        // endpoint starts the right ray, and vice versa.
        let lo = left.into_bounds().0;
        let hi = right.into_bounds().1;
        if positive == other_positive {
            return Ok(SetImage::Defined(Bounds::new(lo, hi)?));
        }
        let (left_upper, right_lower) = (hi, lo);
        Ok(SetImage::Partial(if left_upper < right_lower {
            PartialRange::Split {
                left_upper,
                right_lower,
            }
        } else {
            PartialRange::Entire
        }))
    }

    /// Enclose principal arctangent in radians over the measurement.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision, unrepresentable bounds or exhausted series.
    pub fn atan_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        self.inverse(precision, Inverse::Atan)
    }

    /// Enclose the principal angles of the independent coordinates
    /// `(x, self)` in radians. The origin alone is undefined. A rectangle
    /// containing the origin and other points yields a partial image.
    /// A rectangle spanning the negative-axis cut uses a single hull.
    ///
    /// At negative x the sign of a zero y selects ±π. A ball touching
    /// zero uses the sign of its center there.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision, arithmetic failures and exhausted series.
    /// If outward rounding alone admits the origin, returns
    /// [`RealError::Unresolved`].
    pub fn atan2_at(&self, x: &Self, precision: usize) -> Result<SetImage<T>, RealError> {
        let mut cx = T::Context::new(precision).map_err(|_| RealError::Limit)?;
        let Some((mut y, horizontal)) = self.pair(x, &mut cx)? else {
            return Ok(SetImage::Empty);
        };
        let origin = y.contains_zero() && horizontal.contains_zero();
        if origin {
            if !self.contains_zero() || !x.contains_zero() {
                return Err(RealError::Unresolved);
            }
            if y.is_singleton() && horizontal.is_singleton() {
                return Ok(SetImage::Undefined);
            }
        }
        // Directed subtraction at center = radius yields -0. At an
        // exact tangency choose the side of the ball, independently of
        // the direction used to round its endpoints.
        if let Self::Ball(ball) = self
            && &ball.center().abs() == ball.radius()
        {
            let (mut lo, mut hi) = y.into_bounds();
            if lo.is_zero() && !ball.center().is_sign_negative() {
                lo = T::ZERO;
            }
            if hi.is_zero() && ball.center().is_sign_negative() {
                hi = -T::ZERO;
            }
            y = Bounds::new(lo, hi)?;
        }
        let mut meter = Meter::new(Limits::new(precision));
        let angles = series::polar(&y, &horizontal, &mut cx, &mut meter)?;
        Ok(if origin {
            SetImage::Partial(PartialRange::Bounded(angles))
        } else {
            SetImage::Defined(angles)
        })
    }

    /// Enclose principal arcsine in radians on the part in [−1, 1].
    /// A measurement touching the domain at one endpoint has a valid image.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision, unrepresentable bounds or exhausted series.
    pub fn asin_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        self.inverse(precision, Inverse::Asin)
    }

    /// Enclose principal arccosine in radians on the part in [−1, 1].
    /// Domain coverage is determined from the original measurement.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision, unrepresentable bounds or exhausted series.
    pub fn acos_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        self.inverse(precision, Inverse::Acos)
    }

    /// Enclose an inverse circular function over the valid part of the set.
    fn inverse(&self, precision: usize, op: Inverse) -> Result<SetImage<T>, RealError> {
        let mut cx = T::Context::new(precision).map_err(|_| RealError::Limit)?;
        let mut meter = Meter::new(Limits::new(precision));
        // Intersect before rounding. Both endpoints of the restricted
        // domain are representable even at one significant digit.
        let (x, full) = match (op, self) {
            (_, Self::Empty) => return Ok(SetImage::Empty),
            (Inverse::Atan, _) => (self.bounds(&mut cx)?, true),
            (_, Self::Interval(x)) => {
                let unit = Bounds::new(-T::ONE, T::ONE)?;
                let (lo, hi) = x.as_bounds();
                let full = *lo >= -T::ONE && *hi <= T::ONE;
                let valid = unit.intersection(x.clone());
                (valid.map(|v| v.round_with(&mut cx)).transpose()?, full)
            }
            (_, Self::Ball(x)) => {
                let unit = Ball::new(T::ZERO, T::ONE)?;
                (unit.intersection_with(x, &mut cx)?, unit.contains_ball(x))
            }
        };
        let Some(x) = x else {
            return Ok(SetImage::Undefined);
        };
        let image = op.enclose(&x, &mut cx, &mut meter)?;
        Ok(if full {
            SetImage::Defined(image)
        } else {
            SetImage::Partial(PartialRange::Bounded(image))
        })
    }

    /// Enclose hyperbolic sine over the measurement.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision, unrepresentable bounds or failed argument reduction.
    pub fn sinh_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        self.hyperbolic(precision, series::sinh, false)
    }

    /// Enclose hyperbolic cosine, including the minimum at zero.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision, unrepresentable bounds or failed argument reduction.
    pub fn cosh_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        self.hyperbolic(precision, series::cosh, true)
    }

    /// Enclose hyperbolic tangent over the measurement.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision, unrepresentable bounds or failed argument reduction.
    pub fn tanh_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        self.hyperbolic(precision, series::tanh, false)
    }

    /// Enclose a hyperbolic function.
    /// Sinh and tanh are increasing. Cosh has just one stationary point.
    fn hyperbolic(
        &self,
        precision: usize,
        f: Unary<T>,
        minimum_at_zero: bool,
    ) -> Result<SetImage<T>, RealError> {
        let mut cx = T::Context::new(precision).map_err(|_| RealError::Limit)?;
        let Some(x) = self.bounds(&mut cx)? else {
            return Ok(SetImage::Empty);
        };
        let mut meter = Meter::new(Limits::new(precision));
        let range = hyperbolic_range(x, minimum_at_zero, |arg| f(arg, &mut cx, &mut meter))?;
        Ok(SetImage::Defined(range))
    }
}

/// Select endpoints after rounding the measurement outwards. On a symmetric
/// domain the odd functions share a single reduction and remainder bound.
fn hyperbolic_range<T: RealEndpoint>(
    x: Bounds<T>,
    cosine: bool,
    mut evaluate: impl FnMut(&Bounds<T>) -> Result<Bounds<T>, RealError>,
) -> Result<Bounds<T>, RealError> {
    if x.is_singleton() {
        return if x.contains_zero() && !cosine {
            Ok(x)
        } else {
            evaluate(&x)
        };
    }
    let crosses_zero = x.contains_zero();
    let (lo, hi) = x.into_bounds();
    if cosine && crosses_zero {
        // The maximum is at the farther endpoint, even when the two
        // original magnitudes rounded to the same value.
        let left = -lo;
        let far = Bounds::singleton(if left > hi { left } else { hi })?;
        let (_, hi) = evaluate(&far)?.into_bounds();
        return Ok(Bounds::new(T::ONE, hi)?);
    }
    if !cosine && crosses_zero && lo.abs() == hi {
        // The upward bound at +a gives the downward bound at -a.
        let (_, upper) = evaluate(&Bounds::singleton(hi)?)?.into_bounds();
        return Ok(Bounds::new(-upper.clone(), upper)?);
    }
    Ok(evaluate(&Bounds::singleton(lo)?)?.hull(evaluate(&Bounds::singleton(hi)?)?))
}

/// Intersect a computed range with the exact range of the function.
fn clipped<T: RealEndpoint>(range: Bounds<T>, unit: Bounds<T>) -> Result<SetImage<T>, RealError> {
    range
        .intersection(unit)
        .map(SetImage::Defined)
        .ok_or(RealError::Arithmetic(crate::ConversionError::Invalid))
}

/// Whether an interval of this width covers a full period of the tangent.
/// Use 3 < π < 4 to avoid computing π unless its digits can matter.
fn whole_period<T: RealEndpoint>(
    width: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<bool, RealError> {
    let (min, max) = width.as_bounds();
    if min >= &T::from(4) {
        return Ok(true);
    }
    if max <= &T::from(3) {
        return Ok(false);
    }
    let pi = series::pi(cx, meter)?;
    let (lower, upper) = pi.as_bounds();
    if min >= upper {
        Ok(true)
    } else if max < lower {
        Ok(false)
    } else {
        Err(RealError::Unresolved)
    }
}

/// A function and its derivative at one endpoint.
struct Sample<T: RealEndpoint> {
    /// Bounds on the function.
    value: Bounds<T>,
    /// Bounds on the derivative.
    slope: Bounds<T>,
}

/// Consecutive stationary points are π apart. An interior maximum
/// requires positive then negative slope, and an interior minimum the
/// reverse. For an arc shorter than π, a maximum also requires at least
/// one positive endpoint value (and a minimum at least one negative one).
fn arc<T: RealEndpoint>(a: &Sample<T>, b: &Sample<T>) -> Result<Bounds<T>, RealError> {
    let (mut lo, mut hi) = a.value.clone().hull(b.value.clone()).into_bounds();
    let (al, ah) = a.slope.as_bounds();
    let (bl, bh) = b.slope.as_bounds();
    if ah > &T::ZERO && bl < &T::ZERO && hi > T::ZERO {
        hi = T::ONE;
    }
    if al < &T::ZERO && bh > &T::ZERO && lo < T::ZERO {
        lo = -T::ONE;
    }
    Ok(Bounds::new(lo, hi)?)
}

#[cfg(test)]
mod tests {
    use super::{Bounds, RealError, hyperbolic_range};
    use crate::Decimal;

    #[test]
    fn hyperbolic_endpoint_counts() -> Result<(), RealError> {
        for (a, b, cosine, count) in [
            (-2, 1, true, 1),
            (-1, 2, true, 1),
            (-2, 2, false, 1),
            (-2, 1, false, 2),
            (1, 2, true, 2),
        ] {
            let x = Bounds::new(Decimal::from(a), Decimal::from(b))?;
            let mut calls = 0;
            let _ = hyperbolic_range(x, cosine, |point| {
                calls += 1;
                if count == 1 {
                    assert_eq!(point, &Bounds::singleton(Decimal::from(2))?);
                }
                Ok(point.clone())
            })?;
            assert_eq!(calls, count);
        }
        Ok(())
    }
}
