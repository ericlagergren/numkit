//! Real Weierstrass elliptic function, normalized at the double pole.

use crate::{BigUint, Context, ConversionError, Decimal, Interval, Operand, Status};

/// Outward decimal endpoints.
type Bounds = Interval<Decimal>;
/// A working enclosure or a failed arithmetic step.
type Evaluation = Result<Bounds, ConversionError>;

/// Small exact integer.
fn point(n: u32) -> Evaluation {
    Bounds::singleton(Decimal::from(n))
}

/// First two nonconstant terms of x² ℘(x), a strict lower bound for
/// the correction whenever at least one invariant is nonzero.
fn leading(a: &Bounds, b: &Bounds, c: &mut Context) -> Evaluation {
    a.div_with(&point(5)?, c)?
        .add_with(&b.div_with(&point(7)?, c)?, c)
}

/// Evaluate r = t² ℘(t) − 1 with A = g₂ t⁴/4 and B = g₃ t⁶/4.
/// Retaining the correction separately avoids cancellation near the pole.
fn correction(mut a: Bounds, mut b: Bounds, c: &mut Context) -> Evaluation {
    let one = point(1)?;
    let three = point(3)?;
    let nine = point(9)?;
    let sixteen = point(16)?;
    let sixty_four = point(64)?;
    let lower = leading(&a, &b, c)?.into_bounds().0;
    let steps = c.p.div_ceil(2);
    let scale = |bits: usize| Bounds::singleton(Decimal::from(BigUint::from(1u8) << bits));
    a = a.div_with(&scale(4 * steps)?, c)?;
    b = b.div_with(&scale(6 * steps)?, c)?;
    // The remaining Laurent terms are positive in sum and bounded
    // by max(|A|, |B|)²/4. Use A² + B² to avoid an endpoint split.
    let tail = a
        .square_with(c)?
        .add_with(&b.square_with(c)?, c)?
        .div_with(&point(4)?, c)?;
    let mut r = leading(&a, &b, c)?.add_with(&tail.hull(point(0)?), c)?;
    for _ in 0..steps {
        let q = one.add_with(&r, c)?;
        let square = q.square_with(c)?;
        let den = square.sub_with(&a, c)?.mul_with(&q, c)?.sub_with(&b, c)?;
        let first = three.mul_add_with(&square, &a, c)?.mul_with(&a, c)?;
        let numerator = nine.mul_with(&b, c)?.mul_add_with(&q, &first, c)?;
        r = r.add_with(&numerator.div_with(&den, c)?, c)?;
        a = a.mul_with(&sixteen, c)?;
        b = b.mul_with(&sixty_four, c)?;
    }
    // This tightens the sign when A/5 and B/7 cancel exactly.
    let (lo, hi) = r.into_bounds();
    Bounds::new(if lo < lower { lower } else { lo }, hi)
}

/// Check the scaled domain outward before using the Laurent estimates.
fn bounds(x: &Decimal, g2: &Decimal, g3: &Decimal, p: usize) -> Evaluation {
    let c = &mut Context {
        p,
        ..Context::DEFAULT
    };
    let square = Bounds::singleton(x.clone())?
        .round_with(c)?
        .square_with(c)?;
    let fourth = square.square_with(c)?;
    let sixth = fourth.mul_with(&square, c)?;
    let mut scaled = |g: &Decimal, power: &Bounds| {
        let v = Bounds::singleton(g.clone())?
            .round_with(c)?
            .mul_with(power, c)?
            .div_with(&point(4)?, c)?;
        let (lo, hi) = v.as_bounds();
        if *hi < -Decimal::ONE || *lo > Decimal::ONE {
            return Err(ConversionError::Range);
        }
        if *lo < -Decimal::ONE || *hi > Decimal::ONE {
            return Err(ConversionError::Inexact);
        }
        Ok(v)
    };
    let a = scaled(g2, &fourth)?;
    let b = scaled(g3, &sixth)?;
    let r = correction(a, b, c)?;
    point(1)?.add_with(&r, c)?.div_with(&square, c)
}

impl Context {
    /// Real Weierstrass elliptic function ℘(x) for invariants g₂ and g₃.
    /// The normalization is ℘′² = 4℘³ − g₂℘ − g₃ with ℘(x) ~ 1/x².
    ///
    /// Supports |g₂ x⁴| ≤ 4 and |g₃ x⁶| ≤ 4. Both signs of zero give
    /// positive infinity and [`Status::DIVISION_BY_ZERO`]. For two zero
    /// invariants, use [`Self::pow_ratio`] with exponent −2.
    ///
    /// Infinite
    /// inputs signal invalid operation. Unsupported finite arguments,
    /// exceeded work limits and undecided rounding return quiet NaN
    /// with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut c = Context::new(10)?;
    /// let p = c.weierstrass_p(&Decimal::ONE, &Decimal::from(4), &Decimal::ZERO);
    /// assert_eq!(p.to_string(), "1.213755986");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn weierstrass_p(
        &mut self,
        x: &impl Operand,
        g2: &impl Operand,
        g3: &impl Operand,
    ) -> Decimal {
        let (x, g2, g3) = (x.as_decimal(), g2.as_decimal(), g3.as_decimal());
        if let Some(nan) = self.nan(&[&x, &g2, &g3]) {
            return nan;
        }
        if !x.is_finite() || !g2.is_finite() || !g3.is_finite() {
            return self.invalid();
        }
        if x.is_zero() {
            self.raise(Status::DIVISION_BY_ZERO);
            return Decimal::INFINITY;
        }
        if g2.is_zero() && g3.is_zero() {
            return self.pow_ratio(x.as_ref(), -2, 1);
        }
        if self.exact {
            return self.limit();
        }
        let Some(mut p) = self.places(0) else {
            return self.limit();
        };
        loop {
            let enclosure = bounds(&x, &g2, &g3, p);
            if matches!(enclosure, Err(e) if e != ConversionError::Inexact) {
                return self.limit();
            }
            if let Ok(interval) = enclosure
                && !interval.contains_zero()
            {
                let (lo, hi) = interval.as_bounds();
                let round = |v, upper| {
                    let mut scratch = *self;
                    scratch.clear_status();
                    let z = scratch.near(v, upper);
                    (z, scratch.status())
                };
                let (a, flags) = round(lo, false);
                let (b, other) = round(hi, true);
                if (a <= *lo || a >= *hi)
                    && a.total_cmp(&b).is_eq()
                    && flags == other
                    && flags.contains(Status::INEXACT)
                {
                    self.raise(flags);
                    return a;
                }
            }
            let Some(next) = crate::math::finer(p) else {
                return self.limit();
            };
            p = next;
        }
    }
}
