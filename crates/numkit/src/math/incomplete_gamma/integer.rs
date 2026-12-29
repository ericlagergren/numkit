//! Directed bounds for positive integer shapes. The two sums also
//! enclose probabilities over measured arguments in `real`.

use super::{STEP_LIMIT, Tail};
use crate::{
    Context, Decimal, Rounding, Status,
    math::{MATH_PLACES, certified_exp},
};

/// Sum x^j/j! for 0 ≤ j < n by Horner's rule.
pub(crate) fn finite(n: u32, x: &Decimal, cx: &mut Context) -> Decimal {
    let mut sum = Decimal::ONE;
    for j in (1..n).rev() {
        let product = cx.mul(&sum, x);
        let term = cx.div(&product, &Decimal::from(j));
        sum = cx.add(&Decimal::ONE, &term);
    }
    sum
}

/// Sum x^j/j! for j ≥ n, retaining the leading term. The true
/// argument is at most n. Its upward approximation may exceed n
/// (64 rounds to 70 at one digit), but still bounds each term.
/// For the true argument, from j ≥ 2n each ratio is below one half,
/// so twice the upper bound on term j covers the entire tail.
/// The early exit only controls width, never validity.
pub(crate) fn series(n: u32, x: &Decimal, cx: &mut Context) -> (Decimal, Decimal) {
    let mut term = Decimal::ONE;
    let mut sum = Decimal::ZERO;
    let mut first = Decimal::ZERO;
    let limit = (2 * n + 4 * cx.precision() as u32).min(STEP_LIMIT as u32);
    for j in 1..=limit {
        let product = cx.mul(&term, x);
        term = cx.div(&product, &Decimal::from(j));
        if j < n {
            continue;
        }
        if j == n {
            first = term.clone();
        }
        if j >= 2 * n {
            let small = term.adjusted() < sum.adjusted() - cx.precision() as i64;
            if small || j == limit || cx.status().contains(Status::UNDERFLOW) {
                if cx.rounding == Rounding::Ceiling {
                    let remainder = cx.mul(&term, &Decimal::from(2));
                    sum = cx.add(&sum, &remainder);
                }
                break;
            }
        }
        sum = cx.add(&sum, &term);
    }
    (sum, first)
}

/// Enclose the direct tail, with exp(−x) supplied in the same direction.
fn endpoint(n: u32, x: &Decimal, mut e: Decimal, lower: bool, mut c: Context) -> Option<Decimal> {
    let t = c.round(x);
    let z = if lower {
        let (sum, lead) = series(n, &t, &mut c);
        let mut z = c.mul(&sum, &e);
        // The integrand exp(−t) t^(n−1)/(n−1)! is strictly below
        // t^(n−1)/(n−1)!. P < x^n/n! resolves even a correction far
        // below the working grid when the leading term is a midpoint.
        if c.rounding == Rounding::Ceiling && z > lead {
            z = lead;
        }
        z
    } else {
        let sum = finite(n, &t, &mut c);
        // exp(−x) may underflow before the polynomial restores its
        // scale. Keep that exponent separate until after multiplication.
        let shift = e.exp;
        e.exp = 0;
        let mut z = c.mul(&sum, &e);
        z.exp = z.exp.checked_add(shift)?;
        z
    };
    let failed = Status::OVERFLOW | Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE;
    if !z.is_finite() || c.status().intersects(failed) {
        return None;
    }
    Some(if z > Decimal::ONE { Decimal::ONE } else { z })
}

/// Use the positive series directly for a small P. Above the shape
/// compute P from directed bounds on Q before destination rounding.
fn bounds(n: u32, x: &Decimal, want: Tail, w: usize) -> Option<(Decimal, Decimal)> {
    let lower = want == Tail::Lower && *x <= Decimal::from(n);
    let (a, b) = certified_exp::signed_bounds(x, w, true)?;
    let mut down = Context::new(w).ok()?.with_rounding(Rounding::Floor);
    let mut up = down.with_rounding(Rounding::Ceiling);
    let lo = endpoint(n, x, a, lower, down)?;
    let hi = endpoint(n, x, b, lower, up)?;
    if !lower && want == Tail::Lower {
        Some((down.sub(&Decimal::ONE, &hi), up.sub(&Decimal::ONE, &lo)))
    } else {
        Some((lo, hi))
    }
}

impl Context {
    /// Both probabilities are transcendental for positive decimal x.
    /// The finite polynomial is positive and rational, and exp(−x) is
    /// transcendental. Project the two open ends, including 0 from above.
    fn project_gamma(&mut self, lo: Decimal, hi: Decimal) -> Option<Decimal> {
        if !lo.is_finite() || !hi.is_finite() || lo >= hi {
            return None;
        }
        let mut work = *self;
        work.clear_status();
        let a = if lo.is_zero() {
            work.extreme(false, false)
        } else {
            work.near(&lo, false)
        };
        let flags = work.clear_status();
        let b = work.near(&hi, true);
        if flags.contains(Status::INEXACT)
            && !flags.intersects(Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE)
            && flags == work.status()
            && a.total_cmp(&b).is_eq()
        {
            self.raise(flags);
            Some(a)
        } else {
            None
        }
    }

    /// Refine bounded positive integer shapes until both projections agree.
    pub(super) fn integer_gamma(&mut self, n: u32, x: &Decimal, want: Tail) -> Decimal {
        let limit = self.math_places().min(MATH_PLACES);
        if self.p > limit {
            return self.limit();
        }
        if x.adjusted() >= 19 {
            // Q ≤ 2^n exp(−x/2) by Markov's inequality.
            return if want == Tail::Upper {
                self.extreme(false, false)
            } else {
                self.near(&Decimal::ONE, true)
            };
        }
        let mut w = (self.p + 16 + x.adjusted().max(0) as usize).min(limit);
        loop {
            if let Some((lo, hi)) = bounds(n, x, want, w)
                && let Some(z) = self.project_gamma(lo, hi)
            {
                return z;
            }
            if w == limit {
                return self.limit();
            }
            w = (2 * w).min(limit);
        }
    }
}
