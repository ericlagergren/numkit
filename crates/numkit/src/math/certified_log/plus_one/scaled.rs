//! Certified base-two and base-ten logarithms of one plus a decimal.

use super::{super::base, shifted};
use crate::{BigInt, Coeff, Context, Decimal, Small, math::finer};

/// Check whether m is an exact positive power of two.
fn binary_exponent(m: &Coeff) -> Option<i64> {
    let n = m.big();
    let zeros = n.trailing_zeros()?;
    (n.bits() == zeros + 1).then_some(zeros as i64)
}

/// Strip trailing zeros symbolically. The positive integer b^n−1
/// has no final zero. For negative x, b^(−n)−1 lies in (−1,−0.5]
/// and its magnitude has exactly n digits after the decimal point.
///
/// The prime 2 occurs exactly once in either base. If the logarithm is
/// rational, the valuation of 1+x at 2 makes it an integer. Return this
/// exponent or `None` for an irrational logarithm.
fn classify(x: &Decimal, ten: bool) -> Option<i64> {
    let zeros = x.coeff.trailing();
    let d = x.precision() - zeros;
    if (x.neg && x.adjusted() != -1) || (!x.neg && x.exp + zeros as i64 != 0) {
        return None;
    }
    if ten {
        return (leading_nines(x) == d).then_some(if x.neg { -(d as i64) } else { d as i64 });
    }
    let last = x.coeff.digit(zeros);
    // Positive powers of two end in 2, 4, 8 or 6. In particular a
    // long all-nines integer never needs the binary coefficient test.
    if (x.neg && last != 5) || (!x.neg && !matches!(last, 1 | 3 | 5 | 7)) {
        return None;
    }
    let m = x.coeff.discard(zeros as i64, false).0;
    if x.neg {
        // 1 − 2^(−d) = (10^d − 5^d) 10^(−d).
        (Small(1).scale(d).sub(&m) == Small(5).pow(d)).then_some(-(d as i64))
    } else {
        binary_exponent(&m.add(&Small(1)))
    }
}

/// Count the initial run without allocating a decimal string.
fn leading_nines(x: &Decimal) -> usize {
    x.coeff
        .iter_digits(x.precision())
        .take_while(|d| *d == 9)
        .count()
}

/// When x itself is a large power, log_b(1+x) is just above its
/// exponent. A long run of nines can also put it just below a power
/// of ten. Exact powers of the shifted input were handled first.
fn near_integer(cx: &mut Context, x: &Decimal, ten: bool) -> Option<Decimal> {
    let k = x.adjusted();
    if x.neg || k < cx.p as i64 + 2 {
        return None;
    }
    let (n, below) = if ten {
        if x.is_power_of_ten() {
            (k, false)
        } else {
            let run = leading_nines(x);
            if run < cx.p + 3 {
                return None;
            }
            // x has k+1 integer digits. A fractional part after k+1
            // nines places x+1 strictly above the next power of ten.
            (k + 1, (run as i64) < k + 1)
        }
    } else {
        let zeros = x.coeff.trailing();
        if x.exp + zeros as i64 != 0 {
            return None;
        }
        (
            binary_exponent(&x.coeff.discard(zeros as i64, false).0)?,
            false,
        )
    };
    Some(cx.near(&Decimal::from(n), below))
}

/// Enclose B |ln(1+x)| for B=10^w. A tiny x retains its exponent
/// so the relative resolution is independent of the exponent gap.
fn numerator(x: &Decimal, w: usize) -> Option<(Decimal, Decimal)> {
    let a = x.adjusted();
    if a + 2 <= -(w as i64) {
        let (mut lo, lost) = if x.precision() <= w + 1 {
            (x.coeff.scale(w + 1 - x.precision()), false)
        } else {
            let (q, lost, _) = x.coeff.discard((x.precision() - w - 1) as i64, false);
            (q, lost)
        };
        let mut hi = lo.add(&Small(u128::from(lost)));
        // 0 < x − ln(1+x) < x² < 10^(a−w). Thus the correction
        // moves the magnitude by less than one normalized grid unit.
        if x.neg {
            hi.increment();
        } else {
            lo = lo.sub(&Small(1));
        }
        return Some((Decimal::raw(false, lo, a), Decimal::raw(false, hi, a)));
    }
    let (lo, hi) = shifted(x, w)?;
    let (a, b) = if x.neg { (-hi, -lo) } else { (lo, hi) };
    (a > BigInt::ZERO).then(|| (Decimal::from(a), Decimal::from(b)))
}

impl Context {
    /// Correctly round log₂(1+x) using the caller's mode. Integral
    /// logarithms are rounded from the exact integer with exponent zero.
    /// The domain, work and exact contexts are those of
    /// [`Self::ln_1p_certified`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding, Status};
    /// let mut cx = Context::new(5)?.with_rounding(Rounding::Floor);
    /// assert_eq!(cx.log2p1_certified(&Decimal::new(-75, 2)), Decimal::from(-2));
    /// assert_eq!(cx.clear_status(), Status::EMPTY);
    /// assert_eq!(cx.log10p1_certified(&Decimal::new(1, 40)).to_string(), "4.3429E-41");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn log2p1_certified(&mut self, x: &Decimal) -> Decimal {
        self.certified_shifted_log(x, false)
    }

    /// Correctly round log₁₀(1+x) using the caller's mode. For powers
    /// of ten, round the exact integral exponent with quantum one.
    /// See [`Self::log2p1_certified`] for the domain and work.
    pub fn log10p1_certified(&mut self, x: &Decimal) -> Decimal {
        self.certified_shifted_log(x, true)
    }

    /// Prove integrality or exclude every rational result before
    /// comparing directed quotients on successively finer grids.
    fn certified_shifted_log(&mut self, x: &Decimal, ten: bool) -> Decimal {
        if !x.is_finite() || x.is_zero() || *x <= -Decimal::ONE {
            return self.ln_1p_certified(x);
        }
        if let Some(n) = classify(x, ten) {
            return self.round(&Decimal::from(n));
        }
        if !self.refinable() {
            return self.limit();
        }
        if let Some(y) = near_integer(self, x, ten) {
            return y;
        }
        let b = Decimal::from(if ten { 10 } else { 2 });
        let mut w = self.p + 16;
        loop {
            if let Some(n) = numerator(x, w)
                && let Some((answer, flags)) = base::ratio(*self, n, &b, w, x.neg)
            {
                self.raise(flags);
                return answer;
            }
            let Some(next) = finer(w) else {
                return self.limit();
            };
            w = next;
        }
    }
}
