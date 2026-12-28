//! Integer-order Bessel functions of the second kind on measurements.

mod hankel;

use crate::{
    Context, Decimal, Rounding, Status,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// Require a finite scalar decision, including for auxiliary J values.
fn checked(x: Decimal, cx: Context) -> Result<Decimal, RealError> {
    let failed = Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE | Status::OVERFLOW;
    if !x.is_finite() || cx.status().intersects(failed) {
        return Err(RealError::Limit);
    }
    Ok(x)
}

/// Nicholson's integral (DLMF 10.9.30) makes J² + Y² decreasing for
/// positive arguments. Use an upper bound on its square root at a.
/// Failure of this optional intersection leaves the Schläfli bound.
fn envelope(n: i32, a: &Decimal, y_low: &Decimal, out: Context) -> Option<Decimal> {
    let mut down = out.with_rounding(Rounding::Floor);
    let mut up = out.with_rounding(Rounding::Ceiling);
    let j_low = checked(down.bessel_j(n, a), down).ok()?;
    let j_high = checked(up.bessel_j(n, a), up).ok()?;
    let y_high = checked(up.bessel_y(n, a), up).ok()?;
    let j = Bounds::new(j_low, j_high).ok()?.square_with(&mut up).ok()?;
    let y = Bounds::new(y_low.clone(), y_high)
        .ok()?
        .square_with(&mut up)
        .ok()?;
    let sum = checked(up.add(j.as_bounds().1, y.as_bounds().1), up).ok()?;
    checked(up.sqrt_round(&sum, Rounding::Ceiling), up).ok()
}

/// Write Y = A − B for n ≥ 0 as in DLMF 10.9.7. The first integral
/// has |A| ≤ 1 and |A'| ≤ 2/π < 2/3. The second is positive decreasing.
/// Thus Y(x) ≥ Y(a) − d and Y(x) ≤ min(1, Y(b) + d) on [a,b],
/// d = min(2, 2(b−a)/3). Only the latter is needed at a = 0.
fn ordinary(
    a: Option<&Decimal>,
    b: &Decimal,
    order: i32,
    out: Context,
    conjugate: bool,
) -> Result<(SetImage, Option<Decimal>), RealError> {
    let reflect = (order < 0 && order % 2 != 0) != conjugate;
    let n = order.abs();
    let mut down = out.with_rounding(Rounding::Floor);
    let mut up = out.with_rounding(Rounding::Ceiling);
    let width = checked(up.sub(b, a.unwrap_or(&Decimal::ZERO)), up)?;
    let pad = if width >= Decimal::from(3) {
        Decimal::from(2)
    } else {
        let twice = checked(up.mul(&width, &Decimal::from(2)), up)?;
        checked(up.div(&twice, &Decimal::from(3)), up)?
    };
    let right = checked(up.bessel_y(n, b), up)?;
    let mut hi = checked(up.add(&right, &pad), up)?;
    if hi > Decimal::ONE {
        hi = Decimal::ONE;
    }
    let Some(a) = a else {
        let ray = if reflect {
            PartialRange::AtLeast(-hi)
        } else {
            PartialRange::AtMost(hi)
        };
        return Ok((SetImage::Partial(ray), None));
    };
    let left = checked(down.bessel_y(n, a), down)?;
    let mut lo = checked(down.sub(&left, &pad), down)?;
    let cap = if width >= Decimal::ONE {
        envelope(n, a, &left, out)
    } else {
        None
    };
    if let Some(bound) = &cap {
        if lo < -bound {
            lo = -bound;
        }
        if hi > *bound {
            hi = bound.clone();
        }
    }
    let y = Bounds::new(lo, hi)?;
    Ok((
        SetImage::Defined(if reflect { y.try_neg()? } else { y }),
        cap,
    ))
}

/// A missing lower endpoint means the original input touches zero.
fn modified(a: Option<&Decimal>, b: &Decimal, n: i32, out: Context) -> Result<SetImage, RealError> {
    // K_n(x) is decreasing by its positive integral (DLMF 10.32.9).
    let mut down = out.with_rounding(Rounding::Floor);
    let min = checked(down.bessel_k(n, b), down)?;
    let Some(a) = a else {
        return Ok(SetImage::Partial(PartialRange::AtLeast(min)));
    };
    let mut up = out.with_rounding(Rounding::Ceiling);
    let max = checked(up.bessel_k(n, a), up)?;
    Ok(SetImage::Defined(Bounds::new(min, max)?))
}

impl RealSet {
    /// Enclose integer-order Yₙ on the positive part of a measurement.
    /// A bound on the oscillatory integral covers interior extrema.
    /// At zero the partial image is unbounded below, or above for
    /// negative odd order.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, PartialRange, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::ONE)?);
    /// assert!(matches!(x.bessel_y_at(1, 16)?, SetImage::Partial(PartialRange::AtMost(_))));
    /// assert!(matches!(x.bessel_y_at(-1, 16)?, SetImage::Partial(PartialRange::AtLeast(_))));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires |n| ≤ 64 and 1 through 256 output digits. The upper
    /// endpoint and any strictly positive lower endpoint must be in
    /// [10⁻¹⁰⁰⁰, 64]. Unsupported work or a required scalar refusal
    /// gives [`RealError::Limit`]. Arithmetic errors propagate.
    pub fn bessel_y_at(&self, n: i32, precision: usize) -> Result<SetImage, RealError> {
        self.on_positive(
            n,
            precision,
            SetImage::Empty,
            SetImage::Undefined,
            |a, b, out| Ok(ordinary(a, b, n, out, false)?.0),
        )
    }

    /// Enclose integer-order modified Kₙ on the positive part of a
    /// measurement. K₋ₙ = Kₙ. Approaching zero gives a partial upper ray.
    ///
    /// # Errors
    ///
    /// The limits of [`Self::bessel_y_at`] apply.
    pub fn bessel_k_at(&self, n: i32, precision: usize) -> Result<SetImage, RealError> {
        self.on_positive(
            n,
            precision,
            SetImage::Empty,
            SetImage::Undefined,
            |a, b, out| modified(a, b, n, out),
        )
    }

    /// Classify zero contact before projection. Never form a discarded
    /// nonpositive lower endpoint, which can be outside the context.
    fn on_positive<T>(
        &self,
        n: i32,
        p: usize,
        empty: T,
        undefined: T,
        evaluate: impl FnOnce(Option<&Decimal>, &Decimal, Context) -> Result<T, RealError>,
    ) -> Result<T, RealError> {
        if n.unsigned_abs() > 64 || !(1..=256).contains(&p) {
            return Err(RealError::Limit);
        }
        if let Self::Ball(ball) = self
            && *ball.center() < Decimal::ZERO
            && ball.center().abs() >= *ball.radius()
        {
            return Ok(undefined);
        }
        let out = Context::new(p).map_err(|_| RealError::Limit)?;
        let image = |a: Option<&Decimal>, b: &Decimal| {
            if *b <= Decimal::ZERO {
                return Ok(undefined);
            }
            if *b > Decimal::from(64)
                || b.adjusted() < -1000
                || a.is_some_and(|x| *x <= Decimal::ZERO || x.adjusted() < -1000)
            {
                return Err(RealError::Limit);
            }
            evaluate(a, b, out)
        };
        match self {
            Self::Empty => Ok(empty),
            Self::Interval(i) => {
                let (a, b) = i.as_bounds();
                image((*a > Decimal::ZERO).then_some(a), b)
            }
            Self::Ball(ball) => {
                let (c, r) = (ball.center(), ball.radius());
                if r.is_zero() {
                    return image(Some(c), c);
                }
                let work = Context::new(p + 24).map_err(|_| RealError::Limit)?;
                let mut up = work.with_rounding(Rounding::Ceiling);
                let b = checked(up.add(c, r), up)?;
                // A true upper endpoint just below the supported minimum
                // may round up to it. Keep the strict work limit.
                if b == Decimal::new(1, 1000) && up.status().contains(Status::INEXACT) {
                    return Err(RealError::Limit);
                }
                let a = if c > r {
                    let mut down = work.with_rounding(Rounding::Floor);
                    Some(checked(down.sub(c, r), down)?)
                } else {
                    None
                };
                image(a.as_ref(), &b)
            }
        }
    }
}
