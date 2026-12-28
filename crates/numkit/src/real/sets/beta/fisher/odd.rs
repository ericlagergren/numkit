//! F probabilities and density when a beta parameter is a half-integer.

use super::{multiply, point, weights};
use crate::{
    Context, Decimal,
    real::{Bounds, Limits, PartialRange, RealError, RealSet, SetImage, adaptive::Meter, series},
};

mod inverse;
pub(in crate::real::sets::beta) use inverse::quantile;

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
pub(in crate::real::sets::beta) struct Law {
    /// Numerator degrees of freedom.
    i: u32,
    /// Denominator degrees of freedom.
    j: u32,
    /// Enclosure of the density constant.
    factor: Bounds,
}

impl Law {
    /// Beta density at s = √x and t = √(1−x). The caller excludes
    /// singular endpoints before requesting the negative powers.
    pub(in crate::real::sets::beta) fn beta_density(
        &self,
        s: &Bounds,
        t: &Bounds,
        cx: &mut Context,
    ) -> Result<Bounds, RealError> {
        // The finite one-sided limits at each jump are exact.
        if self.i == 2 && s.contains_zero() && s.is_singleton() {
            return Ok(Bounds::singleton(Decimal::new(5 * i128::from(self.j), 1))?);
        }
        if self.j == 2 && t.contains_zero() && t.is_singleton() {
            return Ok(Bounds::singleton(Decimal::new(5 * i128::from(self.i), 1))?);
        }
        let mut y = self
            .factor
            .mul_with(&point(self.j)?, cx)?
            .div_with(&point(self.i)?, cx)?;
        for (n, z) in [(self.i, s), (self.j, t)] {
            y = if n == 1 {
                if z.contains_zero() {
                    return Err(RealError::Unresolved);
                }
                y.div_with(z, cx)?
            } else {
                multiply(y, z, n - 2, cx)?
            };
        }
        Ok(y)
    }

    /// Enclose the common normalization factor for these degrees of freedom.
    pub(in crate::real::sets::beta) fn new(
        i: u32,
        j: u32,
        cx: &mut Context,
    ) -> Result<Self, RealError> {
        Ok(Self {
            i,
            j,
            factor: constant(i, j, cx)?,
        })
    }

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

    /// Enclose the square roots of the complementary beta coordinates.
    fn roots(&self, x: &Decimal, cx: &mut Context) -> Result<(Bounds, Bounds), RealError> {
        // Use total = ix+j below one, i+j/x above. Take √x
        // separately so the smaller weight may underflow without
        // destroying its representable square root.
        let (u, v) = weights(x, self.i, self.j, cx)?;
        let total = u.add_with(&v, cx)?;
        let mut s = point(self.i)?.div_with(&total, cx)?.sqrt_with(cx)?;
        let mut t = point(self.j)?.div_with(&total, cx)?.sqrt_with(cx)?;
        let root = Bounds::singleton(x.clone())?.sqrt_with(cx)?;
        if *x > Decimal::ONE {
            t = t.div_with(&root, cx)?;
        } else {
            s = s.mul_with(&root, cx)?;
        }
        Ok((s, t))
    }

    /// Evaluate the density at one nonnegative endpoint.
    fn endpoint(&self, x: &Decimal, cx: &mut Context) -> Result<Bounds, RealError> {
        if x.is_zero() {
            return point(u32::from(self.i == 2));
        }
        let (s, t) = self.roots(x, cx)?;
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

/// Project max(0,x). The density caller separately classifies
/// nonpositive support, including the singular case at i = 1.
fn project(x: &RealSet, mut digits: usize) -> Result<Bounds, RealError> {
    let b = match x {
        RealSet::Interval(t) => {
            let (lo, hi) = t.as_bounds();
            if *hi <= Decimal::ZERO {
                return point(0);
            }
            let left = if *lo < Decimal::ZERO {
                Decimal::ZERO
            } else {
                lo.clone()
            };
            return Ok(Bounds::new(left, hi.clone())?);
        }
        RealSet::Ball(b) if *b.center() <= -b.radius() => return point(0),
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
pub(in crate::real::sets::beta) fn density(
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
    let law = Law::new(i, j, &mut cx)?;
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

/// Σ (a+b)_k z^k/(a+1)_k, where a=i/2 and b=j/2. For k ≥ 160
/// each following ratio is at most 0.51 (k+65)/(k+1.5) < 3/4.
/// For z ≤ 0.01, even at k = 0 this bound with 0.01 in place
/// of 0.51 is below 1/2 and decreases thereafter.
/// The stopping test only affects width. Always include an upper
/// bound of four times the first omitted term.
fn sum(i: u32, j: u32, z: &Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
    if *z.as_bounds().1 > Decimal::new(51, 2) {
        return Err(RealError::Unresolved);
    }
    let mut term = point(1)?;
    let mut total = term.clone();
    let digits = cx.precision() as u32;
    let steps = 160 + 6 * digits;
    let small = *z.as_bounds().1 <= Decimal::new(1, 2);
    for k in 0..steps {
        term = term
            .mul_with(z, cx)?
            .mul_with(&point(i + j + 2 * k)?, cx)?
            .div_with(&point(i + 2 + 2 * k)?, cx)?;
        if small || k + 1 >= 160 {
            let hi = term.as_bounds().1;
            if k + 1 == steps || hi.adjusted() + i64::from(digits) < total.as_bounds().0.adjusted()
            {
                let error = Bounds::new(Decimal::ZERO, hi.clone())?.mul_with(&point(4)?, cx)?;
                return Ok(total.add_with(&error, cx)?);
            }
        }
        total = total.add_with(&term, cx)?;
    }
    Err(RealError::Limit)
}

impl Law {
    /// Enclose the lower or upper Fisher tail at a nonnegative argument.
    fn probability(&self, x: &Decimal, upper: bool, cx: &mut Context) -> Result<Bounds, RealError> {
        if x.is_zero() {
            return point(u32::from(upper));
        }
        if self.i == self.j && *x == Decimal::ONE {
            return Ok(Bounds::singleton(Decimal::new(5, 1))?);
        }
        let (s, t) = self.roots(x, cx)?;
        self.beta_tail(&s, &t, upper, cx)
    }

    /// Use the positive series in the smaller coordinate. Its
    /// complement has argument at least 0.49 so the beta integral
    /// over [0.48,0.49] bounds it below by 0.48^65/400.
    pub(in crate::real::sets::beta) fn beta_tail(
        &self,
        s: &Bounds,
        t: &Bounds,
        upper: bool,
        cx: &mut Context,
    ) -> Result<Bounds, RealError> {
        let swap = t.as_bounds().1 < s.as_bounds().1;
        let (i, j, root) = if swap {
            (self.j, self.i, t)
        } else {
            (self.i, self.j, s)
        };
        let series = sum(i, j, &root.square_with(cx)?, cx)?;
        // Recover 1/((i/2) B(i/2,j/2)) from the density factor
        // (self.i/self.j)/B, including when the shapes are swapped.
        let factor = self
            .factor
            .mul_with(&point(2 * self.j)?, cx)?
            .div_with(&point(self.i * i)?, cx)?;
        let y = factor.mul_with(&series, cx)?;
        let y = multiply(y, s, self.i, cx)?;
        let y = multiply(y, t, self.j, cx)?;
        let unit = Bounds::new(Decimal::ZERO, Decimal::ONE)?;
        let y = y.intersection(unit).ok_or(RealError::Unresolved)?;
        if swap == upper {
            Ok(y)
        } else {
            Ok(point(1)?.sub_with(&y, cx)?)
        }
    }
}

/// Enclose the requested tail at both ends of the measured argument.
pub(super) fn tail(
    input: &RealSet,
    i: u32,
    j: u32,
    p: usize,
    upper: bool,
) -> Result<SetImage, RealError> {
    if matches!(input, RealSet::Empty) {
        return Ok(SetImage::Empty);
    }
    let mut cx = Context::new(p + 40).map_err(|_| RealError::Limit)?;
    let x = project(input, cx.precision())?;
    let (lo, hi) = x.as_bounds();
    if hi.is_zero() {
        return Ok(SetImage::Defined(point(u32::from(upper))?));
    }
    let law = Law::new(i, j, &mut cx)?;
    let (left, right) = if upper { (hi, lo) } else { (lo, hi) };
    let mut range = law.probability(left, upper, &mut cx)?;
    if left != right {
        range = Bounds::new(
            range.into_bounds().0,
            law.probability(right, upper, &mut cx)?.into_bounds().1,
        )?;
    }
    let mut out = Context::new(p).map_err(|_| RealError::Limit)?;
    Ok(SetImage::Defined(range.round_with(&mut out)?))
}
