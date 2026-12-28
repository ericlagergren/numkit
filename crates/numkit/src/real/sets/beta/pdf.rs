//! Densities of the standard Student t and Fisher F distributions.

mod odd;

use super::{choose, fisher, student};
use crate::{
    Context, Decimal,
    real::{Bounds, Limits, RealError, RealSet, SetImage, adaptive::Meter, series},
};

/// Enclose a small integer exactly.
fn point(n: u32) -> Result<Bounds, RealError> {
    Ok(Bounds::singleton(Decimal::from(n))?)
}

/// Accumulate a short integer power into the normalization factor.
/// Forming a positive power directly avoids a large reciprocal.
fn multiply(mut value: Bounds, x: &Bounds, n: u32, cx: &mut Context) -> Result<Bounds, RealError> {
    for _ in 0..n {
        value = value.mul_with(x, cx)?;
    }
    Ok(value)
}

/// The density at zero depends on the parity of ν. At ν = 2m it
/// equals m C_m / √ν. At ν = 2m+1 it is 1 / (π C_m √ν).
fn student_peak(df: u32, cx: &mut Context) -> Result<Bounds, RealError> {
    let m = df / 2;
    let c = student::cosine_factor(m, cx)?;
    let root = point(df)?.sqrt_with(cx)?;
    if df.is_multiple_of(2) {
        return Ok(c.mul_with(&point(m)?, cx)?.div_with(&root, cx)?);
    }
    let mut limits = Limits::new(cx.precision());
    limits.max_terms = 2 * (4 * cx.precision() + 9);
    let pi = series::pi(cx, &mut Meter::new(limits))?;
    let denominator = pi.mul_with(&c, cx)?.mul_with(&root, cx)?;
    Ok(point(1)?.div_with(&denominator, cx)?)
}

/// Multiply the peak by (ν/(ν+t²))^((ν+1)/2).
fn student_pdf(t: &Decimal, df: u32, peak: &Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
    if t.is_zero() {
        return Ok(peak.clone());
    }
    let (v, r) = student::scaled(t.abs(), df, cx)?;
    let total = v.square_with(cx)?.add_with(&r, cx)?;
    let w = r.div_with(&total, cx)?;
    let mut value = multiply(peak.clone(), &w, df.div_ceil(2), cx)?;
    if df.is_multiple_of(2) {
        value = value.mul_with(&w.sqrt_with(cx)?, cx)?;
    }
    Ok(value)
}

/// For z = ax/(ax+b), the density is
/// a choose(a+b−1,b) z^(a−1) (1−z)^(b+1).
fn fisher_pdf(u: Bounds, v: Bounds, a: u32, b: u32, cx: &mut Context) -> Result<Bounds, RealError> {
    let total = u.add_with(&v, cx)?;
    let z = u.div_with(&total, cx)?;
    let w = v.div_with(&total, cx)?;
    let constant = u128::from(a) * choose(a + b - 1, b);
    let factor = Bounds::singleton(Decimal::from(constant))?;
    let value = multiply(factor, &z, a - 1, cx)?;
    multiply(value, &w, b + 1, cx)
}

impl RealSet {
    /// Enclose the standard Student t density. The density is symmetric
    /// and decreases with absolute distance from zero.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::singleton(Decimal::ZERO)?);
    /// let peak = Bounds::singleton(Decimal::new(375, 3))?;
    /// assert_eq!(x.student_t_pdf_at(4,16)?, SetImage::Defined(peak));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Zero degrees of freedom gives [`RealError::Domain`]. More than 64
    /// degrees of freedom or precision outside 1 through 4,096 digits
    /// (1 through 256 for odd degrees) gives [`RealError::Limit`].
    /// Arithmetic errors propagate.
    pub fn student_t_pdf_at(&self, df: u32, precision: usize) -> Result<SetImage, RealError> {
        if df == 0 {
            return Err(RealError::Domain);
        }
        let limit = if df.is_multiple_of(2) { 4096 } else { 256 };
        if df > 64 || !(1..=limit).contains(&precision) {
            return Err(RealError::Limit);
        }
        let mut cx = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
        let Some(x) = self.bounds(&mut cx)? else {
            return Ok(SetImage::Empty);
        };
        let peak = student_peak(df, &mut cx)?;
        let (l, h) = x.as_bounds();
        let mut range = student_pdf(l, df, &peak, &mut cx)?;
        if l != h {
            range = range.hull(student_pdf(h, df, &peak, &mut cx)?);
            if x.contains_zero() {
                range = range.hull(peak);
            }
        }
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        Ok(SetImage::Defined(range.round_with(&mut out)?))
    }

    /// Enclose the Fisher F density with fixed integer numerator and
    /// denominator degrees of freedom. Negative arguments give zero.
    /// At zero the density is one for df1 = 2 and zero for larger df1.
    /// For df1 = 1 exclude zero, with a partial ray for measurements
    /// approaching it from the right.
    ///
    /// # Errors
    ///
    /// A zero degree gives [`RealError::Domain`]. Require df1 + df2
    /// at most 130 and 1 through 4,096 significant digits, reduced to
    /// 1 through 256 when either degree is odd. Exceeding these limits
    /// gives [`RealError::Limit`]. On the odd path loss of a positive
    /// ball endpoint after 8192 projection digits gives
    /// [`RealError::Unresolved`]. Arithmetic errors propagate.
    pub fn f_pdf_at(&self, df1: u32, df2: u32, precision: usize) -> Result<SetImage, RealError> {
        if df1 == 0 || df2 == 0 {
            return Err(RealError::Domain);
        }
        let odd = !df1.is_multiple_of(2) || !df2.is_multiple_of(2);
        let limit = if odd { 256 } else { 4096 };
        if u64::from(df1) + u64::from(df2) > 130 || !(1..=limit).contains(&precision) {
            return Err(RealError::Limit);
        }
        let (exterior, contact) = match self {
            Self::Empty => return Ok(SetImage::Empty),
            Self::Interval(x) => (*x.as_bounds().0 < Decimal::ZERO, x.contains_zero()),
            Self::Ball(x) => (x.center() < x.radius(), x.contains(&Decimal::ZERO)),
        };
        if exterior && !contact {
            return Ok(SetImage::Defined(point(0)?));
        }
        if odd {
            return odd::density(self, df1, df2, precision, exterior, contact);
        }
        let mut cx = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
        let x = self.fisher_input(&mut cx)?.ok_or(RealError::Unresolved)?;
        let (a, b) = (df1 / 2, df2 / 2);
        let mut at = |v: &Decimal| -> Result<Bounds, RealError> {
            let (u, w) = fisher::weights(v, a, b, &mut cx)?;
            fisher_pdf(u, w, a, b, &mut cx)
        };
        let (l, h) = x.as_bounds();
        let mut range = at(l)?;
        if l != h {
            range = range.hull(at(h)?);
            // z = (a−1)/(a+b) at the interior peak. Use both
            // integer weights directly if the mode might be present.
            if a > 1 {
                let mode = point(b * (a - 1))?.div_with(&point(a * (b + 1))?, &mut cx)?;
                if mode.intersection(x).is_some() {
                    range = range.hull(fisher_pdf(point(a - 1)?, point(b + 1)?, a, b, &mut cx)?);
                }
            }
        }
        if exterior {
            range = range.hull(point(0)?);
        }
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        Ok(SetImage::Defined(range.round_with(&mut out)?))
    }
}
