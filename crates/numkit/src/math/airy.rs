//! Real Airy functions from the two independent Taylor solutions of y′′=xy.

use crate::{Context, Decimal, Operand, Rounding, Small, Status};

/// Largest requested precision for the series.
const PRECISION: usize = 512;
/// All four initial values lie strictly between adjacent decimals
/// with 1,040 places. Keep every working grid coarser than those.
const WORK: usize = 1024;
/// Maximum number of paired recurrence steps in one attempt.
const STEPS: u32 = 2048;

/// One side of the positive term magnitudes. Signs are applied to the
/// running sum after the interval for each term is known.
struct Side {
    /// Scratch context with one fixed rounding direction.
    c: Context,
    /// Bound on |x|³.
    cube: Decimal,
    /// Magnitude of the term of degree 3k.
    a: Decimal,
    /// Magnitude of the term of degree 3k+1.
    b: Decimal,
    /// Bound on the signed partial sum.
    sum: Decimal,
}

impl Side {
    /// Multiply the initial derivative magnitude by |x|.
    fn new(mut c: Context, x: &Decimal, a: Decimal, derivative: Decimal) -> Self {
        let x = c.round(x);
        let b = c.mul(&derivative, &x);
        let square = c.mul(&x, &x);
        let cube = c.mul(&square, &x);
        Self {
            c,
            cube,
            a,
            b,
            sum: Decimal::ZERO,
        }
    }

    /// Update a coefficient of degree j from degree j−3 using j(j−1).
    fn advance(&mut self, j: u32) {
        self.a = self
            .c
            .mul_div(&self.a, &self.cube, &Decimal::from(j * (j - 1)));
        self.b = self
            .c
            .mul_div(&self.b, &self.cube, &Decimal::from(j * (j + 1)));
    }

    /// Include both terms, using the opposite endpoint for subtraction.
    fn include(&mut self, other: &Self, negative: bool, derivative_negative: bool) {
        self.sum = if negative {
            self.c.sub(&self.sum, &other.a)
        } else {
            self.c.add(&self.sum, &self.a)
        };
        self.sum = if derivative_negative {
            self.c.sub(&self.sum, &other.b)
        } else {
            self.c.add(&self.sum, &self.b)
        };
    }
}

/// Initial magnitudes from the gamma values at one and two thirds.
/// The checked-in decimals are strict lower bounds from tools/airy.py.
fn initial(bi: bool) -> Option<(Decimal, Decimal)> {
    let line = include_str!("airy_constants.txt")
        .lines()
        .nth(usize::from(bi))?;
    let (a, b) = line.split_once(' ')?;
    Some((a.parse().ok()?, b.parse().ok()?))
}

/// Enclose both Taylor series at precision p. Do not round the signed
/// argument until after determining the signs of the two starting terms.
fn bounds(
    x: &Decimal,
    bi: bool,
    p: usize,
    initial: &(Decimal, Decimal),
) -> Option<(Decimal, Decimal)> {
    let c = Context {
        p,
        ..Context::DEFAULT
    };
    let mut down = c.with_rounding(Rounding::Floor);
    let mut up = c.with_rounding(Rounding::Ceiling);
    let a = down.round(&initial.0);
    let b = down.round(&initial.1);
    let h = up.next_plus(&a);
    let k = up.next_plus(&b);
    if x.is_zero() {
        return Some((a, h));
    }
    if x.adjusted() < -(p as i64 + 2) {
        // Initial magnitudes are < 1, and both series have ratios
        // below 1/2 here. The displacement is bounded by 4|x|.
        let radius = Decimal::raw(false, Small(1), -(p as i64));
        return Some((down.sub(&a, &radius), up.add(&h, &radius)));
    }
    let v = x.abs();
    let mut lo = Side::new(down, &v, a, b);
    let mut hi = Side::new(up, &v, h, k);
    let twice = Decimal::from(2);
    let twice_cube = hi.c.mul(&hi.cube, &twice);
    for j in 0..STEPS {
        let negative = x.neg && j % 2 == 1;
        let derivative_negative = negative ^ x.neg ^ !bi;
        lo.include(&hi, negative, derivative_negative);
        hi.include(&lo, negative, derivative_negative);
        let degree = 3 * (j + 1);
        lo.advance(degree);
        hi.advance(degree);
        if hi.a.adjusted().max(hi.b.adjusted()) < -(p as i64)
            && Decimal::from(degree * (degree - 1)) >= twice_cube
        {
            // Every later ratio is even smaller. Bound each remaining
            // tail by twice its first omitted magnitude.
            let next = hi.c.add(&hi.a, &hi.b);
            let tail = hi.c.mul(&next, &twice);
            return Some((lo.c.sub(&lo.sum, &tail), hi.c.add(&hi.sum, &tail)));
        }
    }
    None
}

/// A necessary condition for the Taylor tail test at the last step.
/// Test a downward approximation so a close case can still be tried.
fn can_expand(x: &Decimal) -> bool {
    let j = 3 * STEPS;
    let mut down = Context::DEFAULT.with_rounding(Rounding::Floor);
    let square = down.mul(x, x);
    let cube = down.mul(&square, x);
    cube <= Decimal::from(j * (j - 1) / 2)
}

mod negative;
mod positive;
mod roots;

impl Context {
    /// Real Airy function Ai(x), the solution of y′′=xy that decays
    /// at positive infinity. Both infinite limits are zero.
    ///
    /// Finite arguments allow up to 512 requested digits. Large negative
    /// arguments require resolving an oscillatory phase within 1,024
    /// working digits.
    /// For large positive x see also [`Self::airy_ai_scaled`].
    /// Exceeding a work limit or failing to resolve cancellation or
    /// rounding returns a quiet NaN with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(10)?;
    /// assert_eq!(cx.airy_ai(&Decimal::ZERO).to_string(), "0.3550280539");
    /// assert_eq!(cx.airy_bi(&Decimal::ZERO).to_string(), "0.6149266274");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn airy_ai(&mut self, x: &impl Operand) -> Decimal {
        self.airy(&x.as_decimal(), false)
    }

    /// Real Airy function Bi(x). The limit at negative infinity is zero
    /// and at positive infinity is positive infinity. Finite arguments
    /// require x ≤ 32 and at most 512 requested digits. Unresolved
    /// rounding or exceeded limits give [`Status::INSUFFICIENT_STORAGE`].
    pub fn airy_bi(&mut self, x: &impl Operand) -> Decimal {
        self.airy(&x.as_decimal(), true)
    }

    /// Retry after cancellation, including near a zero or for Ai(x)
    /// where the individual series can be much larger than their sum.
    fn airy(&mut self, x: &Decimal, bi: bool) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_infinite() {
            return if bi && !x.neg {
                Decimal::INFINITY
            } else {
                self.round(&Decimal::ZERO)
            };
        }
        if !bi && *x > Decimal::from(32) {
            return self.positive_ai(x, false);
        }
        if self.exact || self.p > PRECISION || *x > Decimal::from(32) {
            return self.limit();
        }
        let mut p = self.p + 48;
        if *x < Decimal::from(-32) {
            let magnitude = x.abs();
            if magnitude.adjusted() >= WORK as i64 {
                return self.limit();
            }
            loop {
                if let Ok(range) = negative::enclose(&magnitude, bi, p)
                    && let Some(y) = self.airy_decision(range.into_bounds())
                {
                    return y;
                }
                if p == WORK {
                    break;
                }
                p = (2 * p).min(WORK);
            }
            if !can_expand(&magnitude) {
                return self.limit();
            }
        }
        let Some(data) = initial(bi) else {
            return self.limit();
        };
        loop {
            let Some(range) = bounds(x, bi, p, &data) else {
                return self.limit();
            };
            if let Some(y) = self.airy_decision(range) {
                return y;
            }
            if p == WORK {
                return self.limit();
            }
            p = (2 * p).min(WORK);
        }
    }

    /// Accept only an unambiguous representation and inexact conditions.
    fn airy_decision(&mut self, (lo, hi): (Decimal, Decimal)) -> Option<Decimal> {
        let mut out = *self;
        out.clear_status();
        let a = out.round(&lo);
        let flags = out.clear_status();
        let b = out.round(&hi);
        if flags.contains(Status::INEXACT)
            && flags == out.status()
            && a.total_cmp(&b).is_eq()
            && (a < lo || a > hi)
        {
            self.raise(flags);
            return Some(a);
        }
        None
    }
}
