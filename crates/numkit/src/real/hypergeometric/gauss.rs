//! Gauss hypergeometric enclosures by a positive series and Pfaff's identity.

use crate::{
    Context, Decimal, Rounding, Status,
    real::{Bounds, RealError, RealSet, SetImage},
};

/// Bound the original measurement and the rounded series argument.
const HALF: Decimal = Decimal::new(5, 1);

/// Positive terms for 1 ≤ a ≤ 16, 0 < b < c and 0 ≤ t ≤ 1/2.
fn positive(a: u64, b: u64, c: u64, t: &Decimal, cx: &mut Context) -> Result<Decimal, RealError> {
    if !t.is_finite() || *t < Decimal::ZERO || *t > HALF {
        return Err(RealError::Limit);
    }
    if t.is_zero() {
        return Ok(Decimal::ONE);
    }
    let mut term = Decimal::ONE;
    let mut sum = Decimal::ONE;
    let digits = cx.precision() as i64;
    for j in 1..=1536u64 {
        // Products are bounded by 1551 × (i32::MAX + 1535).
        let numerator = Decimal::from((a + j - 1) * (b + j - 1));
        let divisor = Decimal::from(j * (c + j - 1));
        let product = cx.mul(&term, t);
        term = cx.mul_div(&product, &numerator, &divisor);
        if !term.is_finite() {
            return Err(RealError::Limit);
        }
        // The following ratios are ≤ (1 + (a−1)/(j+1))/2 ≤ 3/4.
        let small = term.adjusted() + digits < sum.adjusted();
        if j >= 2 * a && (small || j == 1536 || cx.status().contains(Status::UNDERFLOW)) {
            if cx.rounding == Rounding::Ceiling {
                let tail = cx.mul(&term, &Decimal::from(4));
                sum = cx.add(&sum, &tail);
            }
            return Ok(sum);
        }
        sum = cx.add(&sum, &term);
    }
    Err(RealError::Limit)
}

/// At negative x, divide the two positive numerators 1 and −x by
/// an opposite bound on 1−x. Each quotient then bounds its exact
/// value in the desired direction. The transformed series increases.
fn endpoint(a: u64, b: u64, c: u64, x: &Decimal, mut cx: Context) -> Result<Decimal, RealError> {
    if a == 0 || b == 0 || x.is_zero() {
        return Ok(Decimal::ONE);
    }
    let value = if b != c && *x > Decimal::ZERO {
        positive(a, b, c, x, &mut cx)?
    } else {
        let mut opposite = cx.with_rounding(if cx.rounding == Rounding::Floor {
            Rounding::Ceiling
        } else {
            Rounding::Floor
        });
        let denominator = opposite.sub(&Decimal::ONE, x);
        if !denominator.is_finite() || denominator <= Decimal::ZERO {
            return Err(RealError::Limit);
        }
        let reciprocal = cx.div(&Decimal::ONE, &denominator);
        let mut factor = reciprocal.clone();
        for _ in 1..a {
            factor = cx.mul(&factor, &reciprocal);
        }
        if b == c {
            factor
        } else {
            let y = cx.div(&(-x), &denominator);
            let series = positive(a, c - b, c, &y, &mut cx)?;
            cx.mul(&factor, &series)
        }
    };
    let failed = Status::OVERFLOW | Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE;
    if !value.is_finite() || cx.status().intersects(failed) {
        return Err(RealError::Limit);
    }
    if x.is_sign_negative() && value > Decimal::ONE {
        return Ok(Decimal::ONE);
    }
    Ok(value)
}

impl RealSet {
    /// Enclose the Gauss function ₂F₁(a, b; c; x) on an interval or ball.
    /// For these integer parameters the function is nondecreasing in x.
    /// An upper parameter of zero gives one. For b = c use (1−x)^(−a).
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::singleton(Decimal::new(5, 1))?);
    /// let four = Bounds::singleton(Decimal::from(4))?;
    /// assert_eq!(x.hyp2f1_at(2, 1, 1, 16)?, SetImage::Defined(four));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Nonpositive c gives [`RealError::Domain`]. Requires 0 ≤ a ≤ 16,
    /// 0 ≤ b ≤ c, |x| ≤ 1/2 and 1 through 256 digits. At most 1,536
    /// terms plus a geometric remainder. Unsupported work gives
    /// [`RealError::Limit`]. Measurement arithmetic errors propagate.
    pub fn hyp2f1_at(
        &self,
        a: i32,
        b: i32,
        c: i32,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        if c <= 0 {
            return Err(RealError::Domain);
        }
        if !(0..=16).contains(&a) || !(0..=c).contains(&b) || !(1..=256).contains(&precision) {
            return Err(RealError::Limit);
        }
        let mut work = Context::new(precision + 24).map_err(|_| RealError::Limit)?;
        let Some(x) = self.bounds(&mut work)? else {
            return Ok(SetImage::Empty);
        };
        let (lo, hi) = x.as_bounds();
        if *lo < -HALF || *hi > HALF {
            return Err(RealError::Limit);
        }
        work.clear_status();
        let (a, b, c) = (a as u64, b as u64, c as u64);
        let lower = endpoint(a, b, c, lo, work.with_rounding(Rounding::Floor))?;
        let upper = endpoint(a, b, c, hi, work.with_rounding(Rounding::Ceiling))?;
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let bounds = Bounds::new(lower, upper)?.round_with(&mut out)?;
        Ok(SetImage::Defined(bounds))
    }
}
