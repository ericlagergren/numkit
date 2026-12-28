//! Cartesian enclosures of the two Hankel functions on real measurements.

use super::{checked, ordinary};
use crate::{
    Ball, Complex, Context, Decimal, Rounding,
    real::{Bounds, ComplexSetImage, PartialRange, RealError, RealSet, SetImage},
};

/// Enclose J on a singleton or [a,b] inside [0,1]. There J₀ decreases
/// and positive orders increase. Reflect negative odd orders last.
fn endpoints(a: &Decimal, b: &Decimal, n: i32, out: Context) -> Result<Bounds, RealError> {
    let (min, max) = if n == 0 { (b, a) } else { (a, b) };
    let mut down = out.with_rounding(Rounding::Floor);
    let mut up = out.with_rounding(Rounding::Ceiling);
    let lo = checked(down.bessel_j(n.abs(), min), down)?;
    let hi = checked(up.bessel_j(n.abs(), max), up)?;
    let j = Bounds::new(lo, hi)?;
    Ok(if n < 0 && n % 2 != 0 { j.try_neg()? } else { j })
}

/// For integer n, DLMF 10.9.6 gives |J| ≤ 1 and |J'| ≤ 2/π.
/// The radius covers any rounding of the midpoint. Nicholson's
/// optional bound for |H| also bounds its real component.
fn real_part(
    a: Option<&Decimal>,
    b: &Decimal,
    n: i32,
    cap: Option<Decimal>,
    out: Context,
) -> Result<Bounds, RealError> {
    let zero = Decimal::ZERO;
    let a = a.unwrap_or(&zero);
    if a == b || *b <= Decimal::ONE {
        return endpoints(a, b, n, out);
    }
    let limit = cap.filter(|x| *x < Decimal::ONE).unwrap_or(Decimal::ONE);
    let mut work = Context::new(out.precision() + 24).map_err(|_| RealError::Limit)?;
    let interval = Bounds::new(a.clone(), b.clone())?;
    let ball = Ball::from_interval_with(interval, &mut work)?;
    if *ball.radius() >= Decimal::from(3) {
        return Ok(Bounds::new(-&limit, limit)?);
    }
    let mut down = out.with_rounding(Rounding::Floor);
    let mut up = out.with_rounding(Rounding::Ceiling);
    let twice = checked(up.mul(ball.radius(), &Decimal::from(2)), up)?;
    let error = checked(up.div(&twice, &Decimal::from(3)), up)?;
    let lower = checked(down.bessel_j(n, ball.center()), down)?;
    let upper = checked(up.bessel_j(n, ball.center()), up)?;
    let mut lo = checked(down.sub(&lower, &error), down)?;
    let mut hi = checked(up.add(&upper, &error), up)?;
    if lo < -&limit {
        lo = -&limit;
    }
    if hi > limit {
        hi = limit;
    }
    Ok(Bounds::new(lo, hi)?)
}

impl RealSet {
    /// Enclose Hₙ⁽¹⁾(x) = Jₙ(x) + i Yₙ(x) on the strictly positive
    /// part of a real interval or ball. An input meeting zero and
    /// extending to positive x has a bounded real component and an
    /// unbounded imaginary ray. The Cartesian enclosure loses the
    /// correlation between components.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, ComplexSetImage, PartialRange, RealSet};
    /// let x = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::ONE)?);
    /// let ComplexSetImage::Partial(z) = x.hankel_1_at(0, 16)? else {
    ///     panic!("expected an unbounded imaginary component");
    /// };
    /// assert!(matches!(z.re, PartialRange::Bounded(_)));
    /// assert!(matches!(z.im, PartialRange::AtMost(_)));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The limits of [`Self::bessel_y_at`] apply, including 1 through
    /// 256 digits and |n| ≤ 64. Failure of a required J or Y evaluation
    /// returns [`RealError::Limit`]. Arithmetic errors propagate.
    pub fn hankel_1_at(&self, n: i32, precision: usize) -> Result<ComplexSetImage, RealError> {
        self.hankel(n, false, precision)
    }

    /// Enclose Hₙ⁽²⁾(x) = Jₙ(x) − i Yₙ(x). Reflect the full imaginary
    /// enclosure, swapping both its endpoint order and rounding directions.
    ///
    /// # Errors
    ///
    /// The domain and work limits of [`Self::hankel_1_at`] apply.
    pub fn hankel_2_at(&self, n: i32, precision: usize) -> Result<ComplexSetImage, RealError> {
        self.hankel(n, true, precision)
    }

    /// Apply the domain test and projection once for both components.
    fn hankel(&self, n: i32, second: bool, p: usize) -> Result<ComplexSetImage, RealError> {
        self.on_positive(
            n,
            p,
            ComplexSetImage::Empty,
            ComplexSetImage::Undefined,
            |a, b, out| {
                let (vertical, cap) = ordinary(a, b, n, out, second)?;
                let re = real_part(a, b, n, cap, out)?;
                Ok(match vertical {
                    SetImage::Defined(im) => ComplexSetImage::Defined(Complex::new(re, im)),
                    SetImage::Partial(im) => {
                        ComplexSetImage::Partial(Complex::new(PartialRange::Bounded(re), im))
                    }
                    SetImage::Empty => ComplexSetImage::Empty,
                    SetImage::Undefined => ComplexSetImage::Undefined,
                })
            },
        )
    }
}
