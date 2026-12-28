//! F density when at least one beta parameter is a half-integer.

use super::{fisher, multiply, point};
use crate::{
    Context, Decimal,
    real::{Bounds, Limits, PartialRange, RealError, RealSet, SetImage, adaptive::Meter, series},
};

/// Γ(d/2), omitting a factor √π when d is odd.
fn product(mut d: u32, cx: &mut Context) -> Result<Bounds, RealError> {
    let mut y = point(1)?;
    while d > 2 {
        d -= 2;
        let x = Decimal::new(i128::from(d) * 5, 1);
        y = y.mul_with(&Bounds::singleton(x)?, cx)?;
    }
    Ok(y)
}

/// With a = i/2, b = j/2 the constant is (a/b)/B(a,b). One
/// odd degree cancels both √π factors. Two leave π below.
fn constant(i: u32, j: u32, cx: &mut Context) -> Result<Bounds, RealError> {
    if i == 2 {
        return point(1);
    }
    let top = point(i)?.mul_with(&product(i + j, cx)?, cx)?;
    let mut bottom = point(j)?
        .mul_with(&product(i, cx)?, cx)?
        .mul_with(&product(j, cx)?, cx)?;
    if !i.is_multiple_of(2) && !j.is_multiple_of(2) {
        let mut limits = Limits::new(cx.precision());
        limits.max_terms = 8 * cx.precision() + 18;
        let pi = series::pi(cx, &mut Meter::new(limits))?;
        bottom = bottom.mul_with(&pi, cx)?;
    }
    Ok(top.div_with(&bottom, cx)?)
}

/// F distribution with its normalization factor enclosed.
struct Density {
    /// Numerator degrees of freedom.
    i: u32,
    /// Denominator degrees of freedom.
    j: u32,
    /// Enclosure of the density constant.
    factor: Bounds,
}

impl Density {
    /// x > 0. The two arguments enclose √z and √(1−z).
    fn value(&self, s: &Bounds, t: &Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
        let y = if self.i == 1 {
            if s.contains_zero() {
                return Err(RealError::Unresolved);
            }
            self.factor.div_with(s, cx)?
        } else {
            multiply(self.factor.clone(), s, self.i - 2, cx)?
        };
        multiply(y, t, self.j + 2, cx)
    }

    /// Evaluate the density at one nonnegative endpoint.
    fn endpoint(&self, x: &Decimal, cx: &mut Context) -> Result<Bounds, RealError> {
        if x.is_zero() {
            return point(u32::from(self.i == 2));
        }
        // Use total = ix+j below one, i+j/x above. Take √x
        // separately so the smaller weight may underflow without
        // destroying its representable square root.
        let (u, v) = fisher::weights(x, self.i, self.j, cx)?;
        let total = u.add_with(&v, cx)?;
        let mut s = point(self.i)?.div_with(&total, cx)?.sqrt_with(cx)?;
        let mut t = point(self.j)?.div_with(&total, cx)?.sqrt_with(cx)?;
        let root = Bounds::singleton(x.clone())?.sqrt_with(cx)?;
        if *x > Decimal::ONE {
            t = t.div_with(&root, cx)?;
        } else {
            s = s.mul_with(&root, cx)?;
        }
        self.value(&s, &t, cx)
    }

    /// Enclose both endpoint values and any interior maximum.
    fn envelope(&self, x: Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
        let (a, b) = x.as_bounds();
        let mut y = self.endpoint(a, cx)?;
        if a == b {
            return Ok(y);
        }
        y = y.hull(self.endpoint(b, cx)?);
        if self.i > 2 {
            let mode =
                point(self.j * (self.i - 2))?.div_with(&point(self.i * (self.j + 2))?, cx)?;
            if mode.intersection(x).is_some() {
                // At the mode the two weights are proportional to
                // i−2 and j+2. Avoid evaluating at a rounded mode.
                let d = point(self.i + self.j)?;
                let s = point(self.i - 2)?.div_with(&d, cx)?.sqrt_with(cx)?;
                let t = point(self.j + 2)?.div_with(&d, cx)?.sqrt_with(cx)?;
                y = y.hull(self.value(&s, &t, cx)?);
            }
        }
        Ok(y)
    }
}

/// The caller has excluded measurements wholly below zero.
fn project(x: &RealSet, mut digits: usize) -> Result<Bounds, RealError> {
    let b = match x {
        RealSet::Interval(t) => {
            let (lo, hi) = t.as_bounds();
            let left = if *lo < Decimal::ZERO {
                Decimal::ZERO
            } else {
                lo.clone()
            };
            return Ok(Bounds::new(left, hi.clone())?);
        }
        RealSet::Ball(b) if b.is_singleton() => return Ok(Bounds::singleton(b.center().clone())?),
        RealSet::Ball(b) => b,
        RealSet::Empty => return Err(RealError::Unresolved),
    };
    loop {
        let mut cx = Context::new(digits).map_err(|_| RealError::Limit)?;
        let t = x.fisher_input(&mut cx)?.ok_or(RealError::Unresolved)?;
        if b.center() <= b.radius() || *t.as_bounds().0 > Decimal::ZERO {
            return Ok(t);
        }
        if digits == 8192 {
            return Err(RealError::Unresolved);
        }
        digits = (2 * digits).min(8192);
    }
}

/// Enclose the odd-degree density, including the singularity at zero.
pub(super) fn density(
    input: &RealSet,
    i: u32,
    j: u32,
    p: usize,
    exterior: bool,
    contact: bool,
) -> Result<SetImage, RealError> {
    let singular = i == 1 && contact;
    if singular {
        let positive = match input {
            RealSet::Interval(x) => *x.as_bounds().1 > Decimal::ZERO,
            RealSet::Ball(b) => *b.center() > -b.radius(),
            RealSet::Empty => return Ok(SetImage::Empty),
        };
        if !positive {
            return Ok(if exterior {
                SetImage::Partial(PartialRange::Bounded(point(0)?))
            } else {
                SetImage::Undefined
            });
        }
        if exterior {
            return Ok(SetImage::Partial(PartialRange::AtLeast(Decimal::ZERO)));
        }
    }
    let mut out = Context::new(p).map_err(|_| RealError::Limit)?;
    let mut cx = Context::new(p + 24).map_err(|_| RealError::Limit)?;
    let x = project(input, cx.precision())?;
    let law = Density {
        i,
        j,
        factor: constant(i, j, &mut cx)?,
    };
    if singular {
        let y = law
            .endpoint(x.as_bounds().1, &mut cx)?
            .round_with(&mut out)?;
        return Ok(SetImage::Partial(PartialRange::AtLeast(y.into_bounds().0)));
    }
    let mut range = law.envelope(x, &mut cx)?;
    if exterior {
        range = range.hull(point(0)?);
    }
    Ok(SetImage::Defined(range.round_with(&mut out)?))
}
