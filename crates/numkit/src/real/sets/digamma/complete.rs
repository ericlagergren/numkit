//! Gamma and its logarithm restricted to positive measured arguments.

mod beta;
mod stirling;

use self::stirling::log_gamma;
use crate::{
    Context, ConversionError, Decimal, Rounding, Status,
    discrete::factorial,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// The tests certify the signs of ψ at LEFT and LEFT + WIDTH.
const LEFT: &str = "146163214496836234126265954232572132846819620400644635129598840859878644035380181024307499273372559275055679336e-110";
/// Certified width of the bracket around the minimum.
const WIDTH: Decimal = Decimal::new(1, 110);

/// Select the original function or its natural logarithm.
#[derive(Clone, Copy)]
enum Scale {
    /// The original value.
    Natural,
    /// Natural logarithm of the original value.
    Log,
}

impl Scale {
    /// Round a log enclosure endpoint or exponentiate it directly
    /// in the final direction.
    fn finish(self, y: &Decimal, mut out: Context) -> Result<Decimal, RealError> {
        let z = match self {
            Self::Log => out.round(y),
            Self::Natural => out.exp_certified_with_limit(y, 1024),
        };
        if !z.is_finite() || out.status().contains(Status::OVERFLOW) {
            return Err(RealError::Limit);
        }
        Ok(z)
    }

    /// Enclose one positive argument, using exact factorials for small integers.
    fn point(self, x: &Decimal, mut out: Context) -> Result<Bounds, RealError> {
        if matches!(self, Self::Natural) && x.is_integer() && *x <= Decimal::from(257) {
            let n = u32::try_from(x).map_err(|_| RealError::Limit)?;
            let value = Decimal::from(factorial(n - 1)?);
            return Ok(Bounds::singleton(value)?.round_with(&mut out)?);
        }
        let (a, b) = log_gamma(x, out.precision())?.into_bounds();
        let lo = self.finish(&a, out.with_rounding(Rounding::Floor))?;
        let hi = self.finish(&b, out.with_rounding(Rounding::Ceiling))?;
        Ok(Bounds::new(lo, hi)?)
    }

    /// Both functions decrease until the unique root of ψ, then
    /// increase. Throughout [1, 2] the slope of log gamma lies in
    /// [−γ, 1−γ] ⊂ (−1, 1). Subtracting WIDTH at LEFT therefore
    /// encloses the minimum even if a measurement cuts the bracket.
    fn image(
        self,
        lo: Option<&Decimal>,
        hi: &Decimal,
        out: Context,
    ) -> Result<SetImage, RealError> {
        if lo == Some(hi) {
            return Ok(SetImage::Defined(self.point(hi, out)?));
        }
        let l = LEFT.parse::<Decimal>().map_err(|_| RealError::Limit)?;
        let mut exact = Context::UNLIMITED;
        let r = exact.add(&l, &WIDTH);
        let minimum = || {
            let y = log_gamma(&l, out.precision())?.into_bounds().0;
            let mut down = Context::new(out.precision() + 32)
                .map_err(|_| RealError::Limit)?
                .with_rounding(Rounding::Floor);
            self.finish(&down.sub(&y, &WIDTH), out.with_rounding(Rounding::Floor))
        };
        let Some(lo) = lo else {
            let low = if *hi <= l {
                self.point(hi, out)?.into_bounds().0
            } else {
                minimum()?
            };
            return Ok(SetImage::Partial(PartialRange::AtLeast(low)));
        };
        let ends = self.point(lo, out)?.hull(self.point(hi, out)?);
        if *hi <= l || *lo >= r {
            return Ok(SetImage::Defined(ends));
        }
        Ok(SetImage::Defined(ends.hull(Bounds::singleton(minimum()?)?)))
    }

    /// Form only the positive endpoints. Retry an inexact projection
    /// near a log zero to retain the sign and size of small displacements.
    fn range(self, x: &RealSet, p: usize) -> Result<SetImage, RealError> {
        if !(1..=96).contains(&p) {
            return Err(RealError::Limit);
        }
        let out = Context::new(p).map_err(|_| RealError::Limit)?;
        let b = match x {
            RealSet::Empty => return Ok(SetImage::Empty),
            RealSet::Interval(i) => {
                let (lo, hi) = i.as_bounds();
                if *hi <= Decimal::ZERO {
                    return Ok(SetImage::Undefined);
                }
                return self.image((*lo > Decimal::ZERO).then_some(lo), hi, out);
            }
            RealSet::Ball(b) => b,
        };
        let (c, r) = (b.center(), b.radius());
        if *c <= -r {
            return Ok(SetImage::Undefined);
        }
        if b.is_singleton() {
            return self.image(Some(c), c, out);
        }
        let mut digits = p + 32;
        loop {
            let work = Context::new(digits).map_err(|_| RealError::Limit)?;
            let mut down = work.with_rounding(Rounding::Floor);
            let mut up = work.with_rounding(Rounding::Ceiling);
            let lo = (c > r).then(|| down.sub(c, r));
            let hi = up.add(c, r);
            if lo.is_none() && hi == Decimal::INFINITY {
                // The valid inputs include (0, 2], already covering
                // the full positive-axis image of either function.
                return self.image(None, &Decimal::from(2), out);
            }
            if lo
                .as_ref()
                .is_some_and(|v| !v.is_finite() || *v <= Decimal::ZERO)
                || !hi.is_finite()
                || hi <= Decimal::ZERO
            {
                return Err(RealError::Limit);
            }
            if digits == super::PROJECTION
                || !(near(&hi, up, p) || lo.as_ref().is_some_and(|v| near(v, down, p)))
            {
                return self.image(lo.as_ref(), &hi, out);
            }
            digits = (2 * digits).min(super::PROJECTION);
        }
    }
}

/// Detect too few guard digits relative to the nearest zero of ln Γ.
fn near(x: &Decimal, mut work: Context, p: usize) -> bool {
    if !work.status().contains(Status::INEXACT)
        || *x < Decimal::new(5, 1)
        || *x > Decimal::new(25, 1)
    {
        return false;
    }
    let k = Decimal::from(if *x < Decimal::new(15, 1) { 1 } else { 2 });
    let d = work.sub(x, &k);
    d.is_zero() || d.adjusted() + (work.precision() as i64) < p as i64 + 8
}

/// Report arithmetic range failures as unsupported work.
fn checked(result: Result<SetImage, RealError>) -> Result<SetImage, RealError> {
    match result {
        Err(RealError::Arithmetic(ConversionError::Range)) => Err(RealError::Limit),
        other => other,
    }
}

impl RealSet {
    /// Enclose Γ on the positive part of a measurement, including its
    /// interior minimum near 1.46163. This is a positive-axis restriction
    /// even where Γ has a continuation to negative arguments. An input
    /// meeting zero and positive values yields an upper-unbounded ray.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(Decimal::ONE, Decimal::from(2))?);
    /// let y = Bounds::new(Decimal::new(88560, 5), Decimal::ONE)?;
    /// assert_eq!(x.gamma_at(5)?, SetImage::Defined(y));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires 1 through 96 significant digits. Unsupported precision,
    /// failed certification, an unrepresentable result or loss of a
    /// positive endpoint gives [`RealError::Limit`]. Other arithmetic
    /// errors propagate. Ranges can widen near a log zero.
    pub fn gamma_at(&self, precision: usize) -> Result<SetImage, RealError> {
        checked(Scale::Natural.range(self, precision))
    }

    /// Enclose ln Γ on x > 0 directly, including values where Γ would
    /// overflow. Keep the displacement from one or two before rounding.
    ///
    /// # Errors
    ///
    /// The same domain and limits apply as for [`Self::gamma_at`].
    pub fn ln_gamma_at(&self, precision: usize) -> Result<SetImage, RealError> {
        checked(Scale::Log.range(self, precision))
    }
}

#[cfg(test)]
mod tests {
    use super::{super::evaluate::endpoint, Context, Decimal, LEFT, RealError, WIDTH};

    #[test]
    fn stationary_bracket_has_opposite_directed_digamma_signs() -> Result<(), RealError> {
        let l = LEFT.parse::<Decimal>().map_err(|_| RealError::Limit)?;
        let mut exact = Context::UNLIMITED;
        let r = exact.add(&l, &WIDTH);
        let out = Context::new(6).map_err(|_| RealError::Limit)?;
        assert!(Decimal::ONE < l && l < r && r < Decimal::from(2));
        assert!(*endpoint(&l, out)?.as_bounds().1 < Decimal::ZERO);
        assert!(*endpoint(&r, out)?.as_bounds().0 > Decimal::ZERO);
        Ok(())
    }
}
