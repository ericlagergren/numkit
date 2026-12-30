//! Gamma densities for n + 1/2, including the singularity at n = 0.

use crate::{
    Context, Decimal, Rounding, Status,
    real::{Bounds, Limits, PartialRange, RealError, RealSet, SetImage, adaptive::Meter, series},
};

/// Apply a certified increasing function with a bounded work budget.
fn certified(
    x: &Bounds,
    work: Context,
    op: fn(&mut Context, &Decimal, usize) -> Decimal,
) -> Result<Bounds, RealError> {
    let endpoint = |v, mode| {
        let mut cx = work.with_rounding(mode);
        cx.clear_status();
        let y = op(&mut cx, v, 1024);
        if y.is_finite() && !cx.status().contains(Status::OVERFLOW) {
            Ok(y)
        } else {
            Err(RealError::Limit)
        }
    };
    let (a, b) = x.as_bounds();
    Ok(Bounds::new(
        endpoint(a, Rounding::Floor)?,
        endpoint(b, Rounding::Ceiling)?,
    )?)
}

/// Enclose the natural logarithm of positive bounds.
fn log(x: &Bounds, work: Context) -> Result<Bounds, RealError> {
    certified(x, work, Context::ln_certified_with_limit)
}

/// Share the normalization and scale between the endpoints and mode.
struct Density<'a> {
    /// Positive scale θ.
    scale: &'a Decimal,
    /// Enclosure of ln θ.
    log_scale: Bounds,
    /// Enclosure of ln Γ(n + 1/2) + ln θ.
    constant: Bounds,
    /// Exponent n − 1/2 of the scaled argument.
    power: Decimal,
}

impl<'a> Density<'a> {
    /// Prepare the density for shape n + 1/2.
    fn new(n: u32, scale: &'a Decimal, work: &mut Context) -> Result<Self, RealError> {
        let mut limits = Limits::new(work.precision());
        limits.max_terms = 8 * work.precision() + 18;
        let pi = series::pi(work, &mut Meter::new(limits))?;
        let mut gamma = pi.sqrt_with(work)?;
        let half = |j| Decimal::new(i128::from(j) * 10 - 5, 1);
        for j in 1..=n {
            gamma = gamma.mul_with(&Bounds::singleton(half(j))?, work)?;
        }
        let log_scale = log(&Bounds::singleton(scale.clone())?, *work)?;
        let constant = log(&gamma, *work)?.add_with(&log_scale, work)?;
        Ok(Self {
            scale,
            log_scale,
            constant,
            power: half(n),
        })
    }

    /// Apply the scale in the logarithm before exponentiation. A tiny
    /// scale can restore an otherwise unrepresentable density.
    fn value(&self, u: &Bounds, log_u: &Bounds, work: &mut Context) -> Result<Bounds, RealError> {
        let exponent = Bounds::singleton(self.power.clone())?
            .mul_with(log_u, work)?
            .sub_with(u, work)?
            .sub_with(&self.constant, work)?;
        certified(&exponent, *work, Context::exp_certified_with_limit)
    }

    /// Enclose the density at one nonnegative endpoint.
    fn endpoint(&self, x: &Decimal, work: &mut Context) -> Result<Bounds, RealError> {
        if x.is_zero() {
            return Ok(Bounds::singleton(Decimal::ZERO)?);
        }
        let low = work.with_rounding(Rounding::Floor).div(x, self.scale);
        if low >= Decimal::new(1, -19) {
            // 63 ln u ≤ u/10. Even the smallest scale leaves
            // 2 exp(−0.9u)/scale below the working grid.
            return Ok(Bounds::new(Decimal::ZERO, work.next_plus(&Decimal::ZERO))?);
        }
        let high = work.with_rounding(Rounding::Ceiling).div(x, self.scale);
        let u = Bounds::new(low, high)?;
        // Form ln(x) − ln(scale) even if the ratio rounds down to zero.
        let log_u = log(&Bounds::singleton(x.clone())?, *work)?.sub_with(&self.log_scale, work)?;
        self.value(&u, &log_u, work)
    }

    /// Enclose both endpoint values and any interior maximum.
    fn envelope(&self, x: &Bounds, work: &mut Context) -> Result<Bounds, RealError> {
        let (a, b) = x.as_bounds();
        let mut y = self.endpoint(a, work)?;
        if a == b {
            return Ok(y);
        }
        y = y.hull(self.endpoint(b, work)?);
        // The logarithmic slope has the sign of n−1/2−u. Test
        // inclusion in unit coordinates to avoid overflow of scale*u.
        let lo = work.with_rounding(Rounding::Floor).div(a, self.scale);
        let hi = work.with_rounding(Rounding::Ceiling).div(b, self.scale);
        if lo.is_nan() || hi.is_nan() {
            return Err(RealError::Limit);
        }
        if lo <= self.power && self.power <= hi {
            let mode = Bounds::singleton(self.power.clone())?;
            y = y.hull(self.value(&mode, &log(&mode, *work)?, work)?);
        }
        Ok(y)
    }
}

/// Keep exact interval endpoints, and retry a projected ball from its
/// original center and radius before letting a positive endpoint vanish.
fn project(input: &RealSet, mut digits: usize) -> Result<Bounds, RealError> {
    let b = match input {
        RealSet::Interval(x) => {
            let (lo, hi) = x.as_bounds();
            return Ok(Bounds::new(
                if *lo <= Decimal::ZERO {
                    Decimal::ZERO
                } else {
                    lo.clone()
                },
                hi.clone(),
            )?);
        }
        RealSet::Ball(b) if b.is_singleton() => return Ok(Bounds::singleton(b.center().clone())?),
        RealSet::Ball(b) => b,
        RealSet::Empty => return Err(RealError::Unresolved),
    };
    loop {
        let cx = Context::new(digits).map_err(|_| RealError::Limit)?;
        let mut up = cx.with_rounding(Rounding::Ceiling);
        let hi = up.add(b.center(), b.radius());
        let lo = if b.center() > b.radius() {
            let mut down = cx.with_rounding(Rounding::Floor);
            let x = down.sub(b.center(), b.radius());
            if x.is_zero() {
                if digits == 8192 {
                    return Err(RealError::Unresolved);
                }
                digits = (2 * digits).min(8192);
                continue;
            }
            x
        } else {
            Decimal::ZERO
        };
        if !hi.is_finite() || !lo.is_finite() {
            return Err(RealError::Limit);
        }
        return Ok(Bounds::new(lo, hi)?);
    }
}

/// Classify support on the original measurement. Only shape 1/2
/// excludes zero. Negative values always contribute density zero.
pub(super) fn density(
    input: &RealSet,
    n: u32,
    scale: &Decimal,
    precision: usize,
) -> Result<SetImage, RealError> {
    if !(1..=256).contains(&precision) {
        return Err(RealError::Limit);
    }
    let zero = Bounds::singleton(Decimal::ZERO)?;
    let (negative, contact, positive) = match input {
        RealSet::Empty => return Ok(SetImage::Empty),
        RealSet::Interval(x) => {
            let (a, b) = x.as_bounds();
            (*a < Decimal::ZERO, x.contains_zero(), *b > Decimal::ZERO)
        }
        RealSet::Ball(b) => (
            b.center() < b.radius(),
            b.contains(&Decimal::ZERO),
            *b.center() > -b.radius(),
        ),
    };
    if !positive {
        return Ok(if n == 0 && contact {
            if negative {
                SetImage::Partial(PartialRange::Bounded(zero))
            } else {
                SetImage::Undefined
            }
        } else {
            SetImage::Defined(zero)
        });
    }
    if n == 0 && negative {
        return Ok(SetImage::Partial(PartialRange::AtLeast(Decimal::ZERO)));
    }
    let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
    let mut work = Context::new(precision + 44).map_err(|_| RealError::Limit)?;
    let x = project(input, work.precision())?;
    let law = Density::new(n, scale, &mut work)?;
    if n == 0 && contact {
        let low = law
            .endpoint(x.as_bounds().1, &mut work)?
            .round_with(&mut out)?;
        return Ok(SetImage::Partial(PartialRange::AtLeast(
            low.into_bounds().0,
        )));
    }
    let range = law.envelope(&x, &mut work)?;
    Ok(SetImage::Defined(range.round_with(&mut out)?))
}
