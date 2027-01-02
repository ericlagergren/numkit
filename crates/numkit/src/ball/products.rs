//! Center-radius kernels for decimal sums and products.
//!
//! An input `a ± r` represents every `a + x` with `|x| <= r`. Bounds on
//! the perturbations use only nonnegative quantities and round toward
//! positive infinity at every step. All kernels add the rounding error of
//! the nominal result separately, except the square crossing zero where
//! both the center and the radius are the same outward bound.

use super::{Ball, Ceiling, Context, ConversionError, Decimal, Rounding, directed};
use crate::{Small, Status};

/// Add two nonnegative bounds, avoiding zero padding across exponent gaps.
/// Even a single nonzero input may still need outward rounding.
fn add_up(cx: &mut Context, x: &Decimal, y: &Decimal) -> Result<Decimal, ConversionError> {
    directed(cx, Ceiling, |c| {
        if x.is_zero() {
            c.round(y)
        } else if y.is_zero() {
            c.round(x)
        } else {
            c.add(x, y)
        }
    })
}

/// Half-even rounding at precision p has error at most half the spacing
/// in the exact result's decade, floored at the subnormal spacing. A carry
/// into a higher decade only increases the bound. Derive the spacing from
/// the adjusted exponent, so trailing zeros and clamping have no effect.
/// An inexact zero is within half the smallest quantum of zero.
pub(super) fn center(
    cx: &mut Context,
    op: impl FnOnce(&mut Context) -> Decimal,
) -> Result<(Decimal, Decimal), ConversionError> {
    let mut inexact = false;
    let m = directed(cx, Rounding::HalfEven, |c| {
        let m = op(c);
        // directed starts with clear flags. A previous operation's inexact
        // flag must not turn an exactly computed point into a wider ball.
        inexact = c.status().contains(Status::INEXACT);
        m
    })?;
    if !inexact {
        return Ok((m, Decimal::ZERO));
    }
    let spacing = m.adjusted() - cx.precision() as i64 + 1;
    let error = if m.is_zero() || spacing <= cx.etiny() {
        // Round half a minimum quantum up without constructing an
        // exponent below Etiny, even at the widest context limits.
        Decimal::raw(false, Small(1), cx.etiny())
    } else {
        Decimal::raw(false, Small(5), spacing - 1)
    };
    Ok((m, error))
}

/// Compute a ball centered at the nearest nominal value. The spread must
/// bound the variation around the exact nominal value. The triangle
/// inequality then justifies adding the independent center error.
fn enclose(
    cx: &mut Context,
    nominal: impl FnOnce(&mut Context) -> Decimal,
    spread: impl FnOnce(&mut Context) -> Result<Decimal, ConversionError>,
) -> Result<Ball<Decimal>, ConversionError> {
    let (m, error) = center(cx, nominal)?;
    let r = spread(cx)?;
    let radius = if error.is_zero() {
        r
    } else {
        add_up(cx, &r, &error)?
    };
    Ball::new(m, radius)
}

impl Ball<Decimal> {
    /// Enclose the sum directly. The center rounds to nearest even. The
    /// radius covers both input radii and the rounding error of the sum.
    /// Arithmetic flags accumulate in `cx` without changing its settings.
    ///
    /// # Errors
    ///
    /// Rejects a center or radius outside the arithmetic limits.
    pub fn add_direct(&self, b: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        enclose(
            cx,
            |c| c.add(&self.center, &b.center),
            |c| add_up(c, &self.radius, &b.radius),
        )
    }

    /// Enclose the difference directly. Subtract the centers using
    /// nearest even and add both radii and the center rounding error.
    ///
    /// # Errors
    ///
    /// Rejects a center or radius outside the arithmetic limits.
    pub fn sub_direct(&self, b: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        enclose(
            cx,
            |c| c.sub(&self.center, &b.center),
            |c| add_up(c, &self.radius, &b.radius),
        )
    }

    /// The perturbation in `(a + x)(b + y)` is `ay + bx + xy`, bounded by
    /// `|a|s + |b|r + rs`. Fuse each stage so no intermediate product is
    /// rounded down or lost to underflow.
    fn product_spread(&self, b: &Self, cx: &mut Context) -> Result<Decimal, ConversionError> {
        let (r, s) = (&self.radius, &b.radius);
        if r.is_zero() && s.is_zero() {
            return Ok(Decimal::ZERO);
        }
        if r.is_zero() {
            return directed(cx, Ceiling, |c| c.mul(&self.center.abs(), s));
        }
        if s.is_zero() {
            return directed(cx, Ceiling, |c| c.mul(&b.center.abs(), r));
        }
        let linear = directed(cx, Ceiling, |c| {
            c.mul_add_mul(&self.center.abs(), s, &b.center.abs(), r)
        })?;
        directed(cx, Ceiling, |c| c.fma(r, s, &linear))
    }

    /// Enclose ab ± cd for one complex component. The center has a single
    /// rounding error. The two product perturbations add in magnitude.
    pub(super) fn product_pair(
        a: &Self,
        b: &Self,
        c: &Self,
        d: &Self,
        subtract: bool,
        cx: &mut Context,
    ) -> Result<Self, ConversionError> {
        enclose(
            cx,
            |work| {
                if subtract {
                    work.mul_sub_mul(&a.center, &b.center, &c.center, &d.center)
                } else {
                    work.mul_add_mul(&a.center, &b.center, &c.center, &d.center)
                }
            },
            |work| {
                let left = a.product_spread(b, work)?;
                let right = c.product_spread(d, work)?;
                add_up(work, &left, &right)
            },
        )
    }

    /// Enclose the product of two independent values directly. For
    /// `a ± r` and `b ± s` with nearest-even product center `m`, the radius
    /// bounds `|a|s + |b|r + rs + |ab - m|` from above.
    ///
    /// # Errors
    ///
    /// Rejects overflow or exhausted storage in the center or radius.
    ///
    /// ```
    /// use numkit::{Ball, Context, Decimal};
    /// let x = Ball::new(Decimal::from(10), Decimal::new(1, 2))?;
    /// let y = Ball::new(Decimal::from(3), Decimal::ZERO)?;
    /// let answer = x.mul_direct(&y, &mut Context::new(6)?)?;
    /// assert_eq!(answer.into_parts(), (Decimal::from(30), Decimal::new(3, 2)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn mul_direct(&self, b: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        enclose(
            cx,
            |c| c.mul(&self.center, &b.center),
            |c| self.product_spread(b, c),
        )
    }

    /// Enclose the square of one variable. When the input contains zero,
    /// an upper bound `h` on `(|a| + r)^2 / 2` gives a ball `h ± h`
    /// covering the entire range from zero. Otherwise use the direct
    /// product bound with the same ball in both positions.
    ///
    /// # Errors
    ///
    /// Rejects overflow or exhausted storage in intermediate or final values.
    pub fn square_direct(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        let magnitude = self.center.abs();
        if self.is_singleton() || self.radius < magnitude {
            return self.mul_direct(self, cx);
        }
        let upper = add_up(cx, &magnitude, &self.radius)?;
        // Halve first to avoid overflowing the full square when its
        // midpoint and radius both fit.
        let half = directed(cx, Ceiling, |c| c.mul(&upper, &Decimal::new(5, 1)))?;
        let h = directed(cx, Ceiling, |c| c.mul(&half, &upper))?;
        Self::new(h.clone(), h)
    }

    /// Enclose `self * b + z` directly. Fuse the nominal product and sum
    /// before the single nearest-even rounding, then add its rounding
    /// error and the radius of `z` to the product spread.
    ///
    /// # Errors
    ///
    /// Rejects overflow or exhausted storage in the fused center or radius.
    pub fn fma_direct(
        &self,
        b: &Self,
        z: &Self,
        cx: &mut Context,
    ) -> Result<Self, ConversionError> {
        enclose(
            cx,
            |c| c.fma(&self.center, &b.center, &z.center),
            |c| {
                let r = self.product_spread(b, c)?;
                add_up(c, &r, &z.radius)
            },
        )
    }
}
