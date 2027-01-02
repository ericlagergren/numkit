//! Principal angles of Cartesian boxes with separate branches at the cut.
use crate::{
    Ball, Complex, Decimal, FloatContext,
    real::{
        Bounds, Limits, RealEndpoint, RealError,
        adaptive::Meter,
        series::{self, Inverse},
    },
};

/// Outward argument bounds in radians. A closed interval may include a
/// limiting angle on the excluded side of the cut. Outward rounding may
/// also place the outer endpoints just beyond ±π.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub enum ArgumentRange<T = Decimal> {
    /// One connected range away from a jump.
    Single(Bounds<T>),
    /// Two disjoint ranges, ordered by increasing angle.
    Split {
        /// Negative angles including a bound on the limit −π.
        lower: Bounds<T>,
        /// Positive angles including a bound on the limit π.
        upper: Bounds<T>,
    },
}

impl<T: RealEndpoint> ArgumentRange<T> {
    /// Smallest closed interval containing the returned components.
    /// A split image loses its angular gap.
    pub fn hull(self) -> Bounds<T> {
        match self {
            Self::Single(x) => x,
            Self::Split { lower, upper } => lower.hull(upper),
        }
    }

    /// Negate every angle, exchanging the two components.
    fn reflected(self) -> Result<Self, RealError> {
        Ok(match self {
            Self::Single(x) => Self::Single(x.try_neg()?),
            Self::Split { lower, upper } => Self::Split {
                lower: upper.try_neg()?,
                upper: lower.try_neg()?,
            },
        })
    }
}

/// Directed argument enclosures for `Complex<Ball<T>>`.
///
/// ```
/// use numkit::{Ball, Complex, Decimal};
/// use numkit::real::{ArgumentRange, ComplexBoxArgument};
///
/// let z = Complex::new(
///     Ball::new(Decimal::from(-2), Decimal::ONE)?,
///     Ball::new(Decimal::ZERO, Decimal::ONE)?,
/// );
/// let ArgumentRange::Split { lower, upper } = z.arg_at(16)? else {
///     return Err(numkit::real::RealError::Unresolved);
/// };
/// assert!(lower.as_bounds().1 < &Decimal::from(-2));
/// assert!(upper.as_bounds().0 > &Decimal::from(2));
/// # Ok::<(), numkit::real::RealError>(())
/// ```
pub trait ComplexBoxArgument<T = Decimal> {
    /// Enclose principal angles in (−π, π], treating both signs of zero
    /// on the negative axis as π. A box crossing that axis or touching it
    /// from below gets two enclosures. Request 1 to 4096 significant digits.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] if the input contains the origin,
    /// including at a corner, or [`RealError::Unresolved`] if outward
    /// rounding alone admits the origin. Invalid precision and exhausted
    /// series give [`RealError::Limit`]. Arithmetic failures propagate.
    fn arg_at(&self, precision: usize) -> Result<ArgumentRange<T>, RealError>;

    /// Enclose angles in [−π, π), selecting −π on the negative axis.
    /// Reflect the input and the principal angles about the real axis.
    ///
    /// # Errors
    ///
    /// The domain, precision and arithmetic limits are those of [`Self::arg_at`].
    fn arg_lower_at(&self, precision: usize) -> Result<ArgumentRange<T>, RealError>;
}

impl<T: RealEndpoint> ComplexBoxArgument<T> for Complex<Ball<T>> {
    fn arg_at(&self, precision: usize) -> Result<ArgumentRange<T>, RealError> {
        if !(1..=4096).contains(&precision) {
            return Err(RealError::Limit);
        }
        if self.contains_zero() {
            return Err(RealError::Domain);
        }
        let p = precision + 16;
        let mut angles = Angles::<T> {
            cx: T::Context::new(p).map_err(|_| RealError::Limit)?,
            meter: Meter::new(Limits::new(p)),
            pi: None,
        };
        let mut out = T::Context::new(precision).map_err(|_| RealError::Limit)?;
        let x = self.re.interval_with(&mut angles.cx)?;
        let y = self.im.interval_with(&mut angles.cx)?;
        let value = if x.as_bounds().0 > &T::ZERO {
            angles.tilt(&y, &x)?
        } else if x.as_bounds().1 < &T::ZERO {
            let tilt = angles.tilt(&y, &x.try_neg()?)?;
            let pi = angles.pi()?;
            // Classify the exact measurement before treating a rounded
            // endpoint of zero as contact with the cut.
            if self.im.center() >= self.im.radius() {
                pi.sub_with(&tilt, &mut angles.cx)?
            } else if self.im.center() < &-self.im.radius().clone() {
                pi.try_neg()?.sub_with(&tilt, &mut angles.cx)?
            } else {
                let (lo, hi) = tilt.into_bounds();
                let below = Bounds::new(lo, T::ZERO)?;
                let above = Bounds::new(T::ZERO, hi)?;
                let upper = pi.sub_with(&above, &mut angles.cx)?;
                let lower = pi.try_neg()?.sub_with(&below, &mut angles.cx)?;
                return Ok(ArgumentRange::Split {
                    lower: lower.round_with(&mut out)?,
                    upper: upper.round_with(&mut out)?,
                });
            }
        } else if y.as_bounds().0 > &T::ZERO {
            angles.vertical(&x, y.as_bounds().0)?
        } else if y.as_bounds().1 < &T::ZERO {
            angles.vertical(&x, &-y.as_bounds().1.clone())?.try_neg()?
        } else {
            return Err(RealError::Unresolved);
        };
        Ok(ArgumentRange::Single(value.round_with(&mut out)?))
    }

    fn arg_lower_at(&self, precision: usize) -> Result<ArgumentRange<T>, RealError> {
        self.clone().conj().arg_at(precision)?.reflected()
    }
}

/// Angle evaluation at one precision, with a shared value of π.
struct Angles<T: RealEndpoint> {
    /// Working context.
    cx: T::Context,
    /// Work counters for the series.
    meter: Meter,
    /// Bounds on π, once needed.
    pi: Option<Bounds<T>>,
}

impl<T: RealEndpoint> Angles<T> {
    /// Bounds on π, computed at most once.
    fn pi(&mut self) -> Result<Bounds<T>, RealError> {
        if let Some(pi) = &self.pi {
            return Ok(pi.clone());
        }
        let pi = series::pi(&mut self.cx, &mut self.meter)?;
        self.pi = Some(pi.clone());
        Ok(pi)
    }

    /// Bounds on π/2.
    fn half_pi(&mut self) -> Result<Bounds<T>, RealError> {
        Ok(self
            .pi()?
            .div_with(&Bounds::singleton(T::from(2))?, &mut self.cx)?)
    }

    /// Angles of a box in the upper half-plane that meets the imaginary axis.
    /// The horizontal interval contains zero, and the vertical interval
    /// is strictly positive after reflection. Both extremes use the least
    /// height. A small angle at the right edge is evaluated directly.
    fn vertical(&mut self, x: &Bounds<T>, height: &T) -> Result<Bounds<T>, RealError> {
        let (a, b) = x.as_bounds();
        let lo = if b.is_zero() {
            self.half_pi()?
        } else {
            self.endpoint(height, b)?
        };
        let hi = if a.is_zero() {
            self.half_pi()?
        } else {
            let acute = self.endpoint(height, &-a.clone())?;
            self.pi()?.sub_with(&acute, &mut self.cx)?
        };
        Ok(Bounds::new(lo.into_bounds().0, hi.into_bounds().1)?)
    }

    /// Arctangent of the quotient of two ranges.
    /// Angle relative to an axis. The denominator stays strictly positive.
    /// At the minimum numerator, minimize the quotient by choosing the
    /// smaller denominator for negative values and the larger otherwise.
    fn tilt(
        &mut self,
        numerator: &Bounds<T>,
        denominator: &Bounds<T>,
    ) -> Result<Bounds<T>, RealError> {
        let (a, b) = numerator.as_bounds();
        let (c, d) = denominator.as_bounds();
        let left = self.endpoint(a, if a < &T::ZERO { c } else { d })?;
        if a == b && (a.is_zero() || c == d) {
            return Ok(left);
        }
        let right = self.endpoint(b, if b > &T::ZERO { c } else { d })?;
        Ok(Bounds::new(left.into_bounds().0, right.into_bounds().1)?)
    }

    /// Arctangent of n/d for d > 0.
    /// Divide only the smaller magnitude by the larger one. The original
    /// slope can be far beyond the full exponent range.
    fn endpoint(&mut self, n: &T, d: &T) -> Result<Bounds<T>, RealError> {
        if n.is_zero() {
            return Ok(Bounds::singleton(T::ZERO)?);
        }
        let magnitude = n.abs();
        let reciprocal = &magnitude > d;
        let (a, b) = if reciprocal {
            (d, &magnitude)
        } else {
            (&magnitude, d)
        };
        let ratio =
            Bounds::singleton(a.clone())?.div_with(&Bounds::singleton(b.clone())?, &mut self.cx)?;
        // 0 <= atan(t) <= t for t >= 0. The symmetric series tail can
        // otherwise extend just past a tiny, exactly represented ratio.
        let mut value = Inverse::Atan
            .enclose(&ratio, &mut self.cx, &mut self.meter)?
            .intersection(Bounds::new(T::ZERO, ratio.into_bounds().1)?)
            .ok_or(RealError::Unresolved)?;
        if reciprocal {
            value = self.half_pi()?.sub_with(&value, &mut self.cx)?;
        }
        if n.is_sign_negative() {
            value = value.try_neg()?;
        }
        Ok(value)
    }
}
