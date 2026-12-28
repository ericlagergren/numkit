//! Even probability densities decreasing with absolute distance from zero.

use crate::{
    Context, Decimal, Rounding, Status,
    real::{Bounds, Limits, RealError, RealSet, SetImage, adaptive::Meter, series},
};

/// Distance beyond which the normal density underflows at any precision.
const CUTOFF: Decimal = Decimal::new(3_000_000_000, 0);

/// Enclose all absolute distances. An upward overflow of |c| + r
/// just means the density lower bound can be replaced by zero.
fn distances(x: &RealSet, work: Context) -> Result<Option<(Decimal, Decimal)>, RealError> {
    let pair = match x {
        RealSet::Empty => return Ok(None),
        RealSet::Interval(i) => {
            let (a, b) = i.as_bounds();
            let (mut low, mut high) = (a.abs(), b.abs());
            if low > high {
                core::mem::swap(&mut low, &mut high);
            }
            if i.contains_zero() {
                low = Decimal::ZERO;
            }
            (low, high)
        }
        RealSet::Ball(b) => {
            let c = b.center().abs();
            let r = b.radius();
            if b.is_singleton() {
                return Ok(Some((c.clone(), c)));
            }
            let mut down = work.with_rounding(Rounding::Floor);
            let mut up = work.with_rounding(Rounding::Ceiling);
            let low = if c <= *r {
                Decimal::ZERO
            } else {
                down.sub(&c, r)
            };
            let high = up.add(&c, r);
            let failed = Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE;
            if !low.is_finite() || high.is_nan() || (down.status() | up.status()).intersects(failed)
            {
                return Err(RealError::Limit);
            }
            (low, high)
        }
    };
    Ok(Some(pair))
}

/// The pair [0, 10^Etiny] encloses a positive underflow.
fn tiny(mut cx: Context) -> Result<Bounds, RealError> {
    Ok(Bounds::new(Decimal::ZERO, cx.next_plus(&Decimal::ZERO))?)
}

/// exp(−r²/2) / √(2π), r ≥ 0. Project before squaring so the
/// product cost is bounded by the working precision.
fn normal(r: &Decimal, divisor: &Bounds, work: &mut Context) -> Result<Bounds, RealError> {
    let arg = Bounds::singleton(r.clone())?.round_with(work)?;
    let exponent = arg
        .square_with(work)?
        .div_with(&Bounds::singleton(Decimal::from(2))?, work)?
        .try_neg()?;
    let (a, b) = exponent.as_bounds();
    let bound = |x, mode| work.with_rounding(mode).exp_certified_with_limit(x, 16_384);
    let lo = bound(a, Rounding::Floor);
    let hi = bound(b, Rounding::Ceiling);
    if !lo.is_finite() || !hi.is_finite() {
        return Err(RealError::Limit);
    }
    Ok(Bounds::new(lo, hi)?.div_with(divisor, work)?)
}

/// 1/(π(1+r²)). For r > 1 divide through by r² first.
fn cauchy(r: &Decimal, pi: &Bounds, work: &mut Context) -> Result<Bounds, RealError> {
    let one = Bounds::singleton(Decimal::ONE)?;
    let arg = Bounds::singleton(r.clone())?.round_with(work)?;
    let (num, square) = if *r > Decimal::ONE {
        let s = one.div_with(&arg, work)?.square_with(work)?;
        (s.clone(), s)
    } else {
        (one.clone(), arg.square_with(work)?)
    };
    let denominator = pi.mul_with(&one.add_with(&square, work)?, work)?;
    Ok(num.div_with(&denominator, work)?)
}

/// The two standard densities.
#[derive(Clone, Copy)]
enum Law {
    /// exp(−x²/2) / √(2π).
    Normal,
    /// 1/(π(1+x²)).
    Cauchy,
}

impl Law {
    /// For the normal cutoff, r²/2 ≥ 4.5·10¹⁸ while ln(10) < 3.
    /// For Cauchy, 1/(π(1+r²)) < 10^(−2 adjusted(r)) when r > 0.
    fn underflows(self, r: &Decimal, out: Context) -> bool {
        match self {
            Self::Normal => *r >= CUTOFF,
            Self::Cauchy => !r.is_zero() && 2 * r.adjusted() >= -out.etiny(),
        }
    }

    /// Enclose the density over a measurement.
    fn image(self, x: &RealSet, p: usize) -> Result<SetImage, RealError> {
        if !(1..=4096).contains(&p) {
            return Err(RealError::Limit);
        }
        let mut out = Context::new(p).map_err(|_| RealError::Limit)?;
        let mut work = Context::new(p + 40).map_err(|_| RealError::Limit)?;
        let Some((near, far)) = distances(x, work)? else {
            return Ok(SetImage::Empty);
        };
        if self.underflows(&near, out) {
            return Ok(SetImage::Defined(tiny(out)?));
        }
        let mut limits = Limits::new(work.precision());
        limits.max_terms = 8 * work.precision() + 18;
        let pi = series::pi(&mut work, &mut Meter::new(limits))?;
        let divisor = match self {
            Self::Normal => pi
                .mul_with(&Bounds::singleton(Decimal::from(2))?, &mut work)?
                .sqrt_with(&mut work)?,
            Self::Cauchy => pi,
        };
        let mut at = |r| match self {
            Self::Normal => normal(r, &divisor, &mut work),
            Self::Cauchy => cauchy(r, &divisor, &mut work),
        };
        let mut range = at(&near)?;
        if near != far {
            let low = if far.is_infinite() || self.underflows(&far, out) {
                Decimal::ZERO
            } else {
                at(&far)?.into_bounds().0
            };
            range = Bounds::new(low, range.into_bounds().1)?;
        }
        Ok(SetImage::Defined(range.round_with(&mut out)?))
    }
}

impl RealSet {
    /// Enclose the standard normal density exp(−x²/2)/√(2π) on
    /// a real measurement. Include the maximum at zero when present.
    /// A positive tail below the output grid retains a nonzero upper bound.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(-Decimal::ONE, Decimal::ONE)?);
    /// let pdf = Bounds::new(Decimal::new(24197, 5), Decimal::new(39895, 5))?;
    /// assert_eq!(x.normal_pdf_at(5)?, SetImage::Defined(pdf));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires 1 through 4,096 significant digits. Unsupported precision
    /// or an inconclusive exponential after 16,384 working places gives
    /// [`RealError::Limit`]. Arithmetic and series errors propagate.
    /// The bounds need not be adjacent.
    pub fn normal_pdf_at(&self, precision: usize) -> Result<SetImage, RealError> {
        Law::Normal.image(self, precision)
    }

    /// Enclose the standard Cauchy density 1/(π(1+x²)) over a real
    /// measurement. Use reciprocal weights at large distances from zero.
    ///
    /// # Errors
    ///
    /// Precision outside 1 through 4,096 digits gives [`RealError::Limit`].
    /// Arithmetic and series errors propagate.
    pub fn cauchy_pdf_at(&self, precision: usize) -> Result<SetImage, RealError> {
        Law::Cauchy.image(self, precision)
    }
}
