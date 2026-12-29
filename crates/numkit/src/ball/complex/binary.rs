//! Binary Cartesian arithmetic with outward-rounded component intervals.

use super::{Ball, Complex, ConversionError, Interval, Status, bounds, guarded};
use crate::{
    FloatContext, Rounding,
    binary::{Context, Float},
};

/// For independent errors |u| ≤ r and |v| ≤ s, bound
/// |(a + u)(b + v) − ab| ≤ |a|s + |b|r + rs.
/// Each term is nonnegative and each operation rounds up.
fn spread(a: &Ball<Float>, b: &Ball<Float>, up: &mut Context) -> Float {
    let cross = up.mul(&a.radius, &b.radius);
    let first = up.fma(&a.center.abs(), &b.radius, &cross);
    up.fma(&b.center.abs(), &a.radius, &first)
}

/// Try an independent enclosure around the exact sum or difference of
/// products. Keep the endpoint enclosure when the intervals cross, even
/// if the new radius is smaller.
fn tighten(
    projected: &mut Ball<Float>,
    [(a, b), (c, d)]: [(&Ball<Float>, &Ball<Float>); 2],
    subtract: bool,
    out: &Context,
    work: &Context,
) {
    if projected.is_singleton() {
        return;
    }
    let mut dest = out.with_rounding(Rounding::HalfEven);
    dest.clear_status();
    let center = if subtract {
        dest.mul_sub_mul(&a.center, &b.center, &c.center, &d.center)
    } else {
        dest.mul_add_mul(&a.center, &b.center, &c.center, &d.center)
    };
    if !dest.status().is_empty() {
        return;
    }

    let mut up = work.with_rounding(Rounding::Ceiling);
    up.clear_status();
    let first = spread(a, b, &mut up);
    let second = spread(c, d, &mut up);
    let sum = up.add(&first, &second);
    dest.rounding = Rounding::Ceiling;
    let radius = dest.round(&sum);
    if work.status().contains(up.status() | dest.status())
        && radius < projected.radius
        && let Ok(candidate) = Ball::new(center, radius)
        && (candidate.center == projected.center || projected.contains_ball(&candidate))
    {
        *projected = candidate;
    }
}

impl Complex<Ball<Float>> {
    /// Add corresponding real and imaginary balls.
    ///
    /// # Errors
    /// Rejects bounds outside the context range.
    pub fn add_with(&self, rhs: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        Ok(Self::new(
            self.re.add_with(&rhs.re, cx)?,
            self.im.add_with(&rhs.im, cx)?,
        ))
    }

    /// Subtract corresponding real and imaginary balls.
    ///
    /// # Errors
    /// Rejects bounds outside the context range.
    pub fn sub_with(&self, rhs: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        Ok(Self::new(
            self.re.sub_with(&rhs.re, cx)?,
            self.im.sub_with(&rhs.im, cx)?,
        ))
    }

    /// Keep the product in endpoint form until the final rounding or division.
    fn product_bounds(
        &self,
        rhs: &Self,
        work: &mut Context,
    ) -> Result<Complex<Interval<Float>>, ConversionError> {
        let a = bounds(&self.re, work)?;
        let b = bounds(&self.im, work)?;
        let c = bounds(&rhs.re, work)?;
        let d = bounds(&rhs.im, work)?;
        let re = a.mul_add_with(&c, &b.mul_with(&d, work)?.try_neg()?, work)?;
        let im = b.mul_add_with(&c, &a.mul_with(&d, work)?, work)?;
        Ok(Complex::new(re, im))
    }

    /// Enclose the product of independent boxes.
    ///
    /// An exactly representable component center can retain small input
    /// radii lost in endpoint rounding. The context keeps all flags from
    /// computing the outward endpoints, even when a tighter ball is used.
    ///
    /// # Errors
    /// Rejects unrepresentable intermediate or result bounds.
    pub fn mul_with(&self, rhs: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        guarded(cx, |out, work| {
            let z = self.product_bounds(rhs, work)?;
            let mut result = Self::new(
                Ball::from_interval_with(z.re, out)?,
                Ball::from_interval_with(z.im, out)?,
            );
            let (a, b, c, d) = (&self.re, &self.im, &rhs.re, &rhs.im);
            // Limit extra products to twice the working precision. Binary
            // sums keep a sticky bit across large exponent gaps.
            if work.status() == (Status::INEXACT | Status::ROUNDED)
                && !out.is_unlimited()
                && [a, b, c, d].iter().all(|x| {
                    x.center.precision() <= work.precision()
                        && x.radius.precision() <= work.precision()
                })
            {
                tighten(&mut result.re, [(a, c), (b, d)], true, out, work);
                tighten(&mut result.im, [(b, c), (a, d)], false, out, work);
            }
            Ok(result)
        })
    }

    /// Enclose the quotient via the conjugate and squared modulus.
    ///
    /// # Errors
    /// Rejects divisors containing the origin or unrepresentable bounds.
    pub fn div_with(&self, rhs: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        if rhs.contains_zero() {
            cx.raise(Status::DIVISION_BY_ZERO);
            return Err(ConversionError::DivisionByZero);
        }
        guarded(cx, |out, work| {
            let d = rhs.squared(work)?;
            if d.contains_zero() {
                return Err(ConversionError::Range);
            }
            let n = self.product_bounds(&rhs.clone().conj(), work)?;
            Ok(Self::new(
                Ball::from_interval_with(n.re.div_with(&d, work)?, out)?,
                Ball::from_interval_with(n.im.div_with(&d, work)?, out)?,
            ))
        })
    }
}
