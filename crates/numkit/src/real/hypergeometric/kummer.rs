//! Kummer's confluent hypergeometric function at integer parameters.

use crate::{
    Context, Decimal, Rounding, Status,
    real::{Bounds, RealError, RealSet, SetImage},
};

/// Sum the positive series for 0 < a < b and 0 < x ≤ 64. Every ratio
/// after term j is at most x/(j+1). At the cap this is below one half.
fn positive(a: u64, b: u64, x: &Decimal, cx: &mut Context) -> Result<Decimal, RealError> {
    let mut term = Decimal::ONE;
    let mut sum = Decimal::ONE;
    let digits = cx.precision() as i64;
    for j in 1..=768u64 {
        // The denominator is at most 768 × (i32::MAX + 767).
        let divisor = Decimal::from(j * (b + j - 1));
        let product = cx.mul(&term, x);
        term = cx.mul_div(&product, &Decimal::from(a + j - 1), &divisor);
        if !term.is_finite() {
            return Err(RealError::Limit);
        }
        let half = Decimal::new(i128::from(5 * (j + 1)), 1);
        let small = term.adjusted() + digits < sum.adjusted();
        if *x <= half && (small || j == 768 || cx.status().contains(Status::UNDERFLOW)) {
            if cx.rounding == Rounding::Ceiling {
                let tail = cx.add(&term, &term);
                sum = cx.add(&sum, &tail);
            }
            return Ok(sum);
        }
        sum = cx.add(&sum, &term);
    }
    Err(RealError::Limit)
}

/// The beta integral is increasing in x. Use the same directed rounding
/// for both positive factors after Kummer's transformation at x < 0.
fn endpoint(a: u64, b: u64, x: &Decimal, mut cx: Context) -> Result<Decimal, RealError> {
    if a == 0 || x.is_zero() {
        return Ok(Decimal::ONE);
    }
    let value = if a == b {
        cx.exp_certified(x)
    } else if x.is_sign_negative() {
        let weight = cx.exp_certified(x);
        let series = positive(b - a, b, &x.abs(), &mut cx)?;
        cx.mul(&weight, &series)
    } else {
        positive(a, b, x, &mut cx)?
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
    /// Enclose Kummer's confluent hypergeometric function ₁F₁(a; b; x)
    /// on an interval or ball. For 0 ≤ a ≤ b with b positive the function
    /// is nondecreasing. It is constant one for a = 0 and exp(x) for a = b.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(-Decimal::ONE, Decimal::ONE)?);
    /// let one = Bounds::singleton(Decimal::ONE)?;
    /// assert_eq!(x.hyp1f1_at(0, 3, 16)?, SetImage::Defined(one));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The parameter family requires b > 0, else [`RealError::Domain`].
    /// Requires 0 ≤ a ≤ b, |x| ≤ 64 and 1 through 256 output digits.
    /// The series uses at most 768 terms plus a geometric tail bound.
    /// Unsupported work or exponential certification failure gives
    /// [`RealError::Limit`]. Measurement arithmetic errors propagate.
    pub fn hyp1f1_at(&self, a: i32, b: i32, precision: usize) -> Result<SetImage, RealError> {
        if b <= 0 {
            return Err(RealError::Domain);
        }
        if !(0..=b).contains(&a) || !(1..=256).contains(&precision) {
            return Err(RealError::Limit);
        }
        let mut work = Context::new(precision + 24).map_err(|_| RealError::Limit)?;
        let Some(x) = self.bounds(&mut work)? else {
            return Ok(SetImage::Empty);
        };
        let (lo, hi) = x.as_bounds();
        if *lo < -super::LIMIT || *hi > super::LIMIT {
            return Err(RealError::Limit);
        }
        work.clear_status();
        let (a, b) = (a as u64, b as u64);
        let lower = endpoint(a, b, lo, work.with_rounding(Rounding::Floor))?;
        let upper = endpoint(a, b, hi, work.with_rounding(Rounding::Ceiling))?;
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let bounds = Bounds::new(lower, upper)?.round_with(&mut out)?;
        Ok(SetImage::Defined(bounds))
    }
}
