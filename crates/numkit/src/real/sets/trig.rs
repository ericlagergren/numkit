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

/// Exact binary64 constants. The rational test below proves
/// H + LOW < π/2 < H + HIGH for both endpoint types.
const H: f64 = core::f64::consts::FRAC_PI_2;
/// Lower endpoint for the low part.
const LOW: f64 = f64::from_bits(0x3c91_a626_3314_5c06);
/// Upper endpoint for the low part.
const HIGH: f64 = f64::from_bits(0x3c91_a626_3314_5c07);

/// Retry an inconclusive cosine sign near ±π/2 using the original
/// interval endpoint. Subtract H before the low part, so the small
/// difference survives even when rounding x alone would lose it.
fn near_pole<T: RealEndpoint>(
    x: &T,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<(Bounds<T>, bool), RealError> {
    let magnitude = x.try_abs()?;
    if magnitude < T::ONE || magnitude > T::from(3) {
        return Err(RealError::Unresolved);
    }
    let high = Bounds::singleton(T::from(H))?;
    let low = Bounds::new(T::from(LOW), T::from(HIGH))?;
    let d = Bounds::singleton(magnitude)?
        .sub_with(&high, cx)?
        .sub_with(&low, cx)?;
    if d.contains_zero() || !series::reduced(&d) {
        return Err(RealError::Unresolved);
    }
    let (sin, cos) = series::sin_cos(&d, cx, meter)?;
    if sin.contains_zero() {
        return Err(RealError::Unresolved);
    }
    // cos(x) = cos(|x|) = −sin(d). Tangent is odd and tan(|x|) = −cot(d).
    let cot = cos.div_with(&sin, cx)?;
    let tangent = if x.is_sign_negative() {
        cot
    } else {
        cot.try_neg()?
    };
    Ok((tangent, sin.as_bounds().1 < &T::ZERO))
}

/// For 0 < a ≤ radix^−ceil(p/2), tan(a) is above a and tanh(a)
/// below it. Either displacement is less than a³ ≤ a·radix^−p.
/// Singleton inputs here are already rounded to the output grid.
/// Keep ordinary evaluation for zeros, uncertain inputs, or if any
/// directed operation fails in the private context.
fn tiny_tangent<T: RealEndpoint>(
    arg: &Bounds<T>,
    hyperbolic: bool,
    mut cx: T::Context,
) -> Option<Bounds<T>> {
    use crate::{
        Rounding::{Ceiling, Floor},
        interval::directed,
    };

    if !arg.is_singleton() || arg.contains_zero() {
        return None;
    }
    let x = arg.as_bounds().0;
    let p = cx.precision();
    let k = i64::try_from(p.div_ceil(2)).ok()?;
    let e = x.adjusted();
    if e > -k || (e == -k && x.total_cmp_abs(&T::unit(k).ok()?).is_gt()) {
        return None;
    }
    let a = x.try_abs().ok()?;
    let step = T::unit(i64::try_from(p).ok()?).ok()?;
    let delta = directed(&mut cx, Ceiling, |c| c.mul(&a, &step)).ok()?;
    if delta.is_zero() || delta > a {
        return None;
    }
    let positive = if hyperbolic {
        let lo = directed(&mut cx, Floor, |c| c.sub(&a, &delta)).ok()?;
        Bounds::new(if lo.is_zero() { T::ZERO } else { lo }, a)
    } else {
        let hi = directed(&mut cx, Ceiling, |c| c.add(&a, &delta)).ok()?;
        Bounds::new(a, hi)
    }
    .ok()?;
    if x.is_sign_negative() {
        positive.try_neg().ok()
    } else {
        Some(positive)
    }
}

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
    /// For intervals, an inconclusive endpoint near ±π/2 gets one
    /// additional sign test using that endpoint before rounding.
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
        let originals = match self {
            Self::Interval(x) => Some(x.as_bounds()),
            _ => None,
        };
        let mut endpoint = |x: &Bounds<T>, original: Option<&T>| -> Result<_, RealError> {
            if let Some(tan) = tiny_tangent(x, false, cx) {
                // This singleton lies in [−1/2, 1/2], where cosine is positive.
                return Ok((tan, true, true));
            }
            let (sin, cos) = series::sin_cos(x, &mut cx, &mut meter)?;
            if cos.contains_zero() {
                let value = original.ok_or(RealError::Unresolved)?;
                let (tan, positive) = near_pole(value, &mut cx, &mut meter)?;
                // This certificate covers just one exact endpoint. The
                // other may round to x from the opposite side of a pole.
                return Ok((tan, positive, false));
            }
            Ok((
                sin.div_with(&cos, &mut cx)?,
                cos.as_bounds().0 > &T::ZERO,
                true,
            ))
        };
        let (left, positive, shared) = endpoint(&a, originals.map(|(l, _)| l))?;
        if shared && a == b && !a.contains_zero() {
            // The shared enclosure contains both endpoints. The cosine
            // test above excludes poles throughout this whole enclosure.
            return Ok(SetImage::Defined(left));
        }
        let (right, other_positive, _) = endpoint(&b, originals.map(|(_, h)| h))?;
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
        self.hyperbolic(
            precision,
            |x, cx, meter| match tiny_tangent(x, true, *cx) {
                Some(tanh) => Ok(tanh),
                None => series::tanh(x, cx, meter),
            },
            false,
        )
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
    use super::{Bounds, H, HIGH, LOW, RealError, hyperbolic_range, tiny_tangent};
    use crate::{
        ConversionError, Decimal, FloatContext, Rational, binary::Float, real::RealEndpoint,
    };

    #[test]
    fn tiny_tangent_checks_the_full_threshold() -> Result<(), RealError> {
        fn check<T: RealEndpoint>(p: usize) -> Result<(), RealError> {
            let cx = T::Context::new(p).map_err(|_| RealError::Limit)?;
            let mut exact = T::Context::UNLIMITED;
            let k = p.div_ceil(2) as i64;
            let x = T::unit(k)?;
            let step = T::unit(k + p as i64)?;
            let inside = exact.sub(&x, &step);
            let outside = exact.add(&x, &T::unit(k + p as i64 - 1)?);
            // Even a value just above the threshold with the same
            // adjusted exponent must stay on the ordinary path.
            for hyperbolic in [false, true] {
                let eligible = |a| tiny_tangent(&a, hyperbolic, cx).is_some();
                for a in [inside.clone(), x.clone()] {
                    assert!(eligible(Bounds::singleton(a.clone())?));
                    assert!(eligible(Bounds::singleton(-a)?));
                }
                for a in [T::ZERO, -T::ZERO, outside.clone(), -outside.clone()] {
                    assert!(!eligible(Bounds::singleton(a)?));
                }
                assert!(!eligible(Bounds::new(inside.clone(), x.clone())?));
                assert!(!eligible(Bounds::new(-x.clone(), x.clone())?));
            }
            Ok(())
        }
        for p in [1, 2, 3, 8, 16, 34, 53, 70, 100] {
            check::<Decimal>(p)?;
            check::<Float>(p)?;
        }
        Ok(())
    }

    #[test]
    fn split_half_pi_contains_the_machin_bounds() -> Result<(), ConversionError> {
        fn atan_recip(d: u128) -> Result<(Rational, Rational), ConversionError> {
            // The alternating series after 32 and 33 terms brackets atan(1/d).
            let mut power = Rational::new(1, d)?;
            let square = &power * &power;
            let mut sum = Rational::ZERO;
            for i in 0..32_u128 {
                let sign = if i % 2 == 0 { 1 } else { -1 };
                sum += &power * Rational::new(sign, 2 * i + 1)?;
                power *= &square;
            }
            let next = power * Rational::new(1, 65)?;
            Ok((sum.clone(), sum + next))
        }
        let (a, b) = atan_recip(5)?;
        let (c, d) = atan_recip(239)?;
        let lower = Rational::from_integer(8) * a - Rational::from_integer(2) * d;
        let upper = Rational::from_integer(8) * b - Rational::from_integer(2) * c;
        assert!(lower < upper);
        for f in [H, LOW, HIGH] {
            assert_eq!(
                Float::from(f).to_rational()?,
                Decimal::from(f).to_rational()?
            );
        }
        let h = Decimal::from(H).to_rational()?;
        assert!(&h + Decimal::from(LOW).to_rational()? < lower);
        assert!(upper < h + Decimal::from(HIGH).to_rational()?);
        Ok(())
    }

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
