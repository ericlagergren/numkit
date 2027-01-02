//! Exact arbitrary-precision accumulation with a single context finish.
//!
//! Terms far apart in magnitude stay in separate bins. A rounded result
//! needs only a window of leading digits and the sign of everything below
//! it, so a wide exponent span costs no more than the digits supplied.

use alloc::{collections::BTreeMap, vec::Vec};
use core::{borrow::Borrow, cmp::Ordering};

use super::Rounded;
use crate::{
    Coeff, Context, ConversionError, Decimal, ExactDivisionError, MAX_EXPONENT, MAX_PRECISION,
    Rounding, Small, coeff::fits,
};

/// Exponents sharing one bin. Aligning inside a bin adds fewer places.
const WIDTH: i64 = 1024;

#[cfg(any(feature = "solve", test))]
mod batch;
pub(super) mod stream;

/// Center a bin on zero so that whole numbers and fractions meet.
const fn bin_key(exp: i64) -> i64 {
    (exp + WIDTH / 2).div_euclid(WIDTH)
}

/// Sum of the terms whose exponents fall in one interval.
#[derive(Clone, Debug)]
struct Bin {
    /// Decimal magnitude, held inline until a carry or alignment promotes it.
    n: Coeff,
    /// Sign of a nonzero sum.
    neg: bool,
    /// Finest exponent of its terms.
    e: i64,
    /// Greatest adjusted exponent of its terms, before any cancellation.
    high: i64,
}

impl Bin {
    /// No terms.
    const EMPTY: Self = Self {
        n: Small(0),
        neg: false,
        e: 0,
        high: i64::MIN,
    };

    /// Express the coefficient at an exponent no greater than its own.
    fn align(&mut self, e: i64) {
        if self.e > e {
            self.n = self.n.scale((self.e - e) as usize);
            self.e = e;
        }
    }

    /// Add without applying a context. Intermediate carries can exceed
    /// the input digit budget and cancel against subsequent terms.
    fn add(&mut self, neg: bool, n: &Coeff, e: i64) {
        if self.n == Small(0) {
            self.n = n.clone();
            self.neg = neg;
            self.e = e;
            return;
        }
        let subtract = self.neg != neg;
        if let Coeff::Large(words) = &mut self.n {
            if !subtract && self.e == e && n.add_to_promoted(words) {
                return;
            }
            let (sum, reverse) = Coeff::accumulate(core::mem::take(words), n, self.e - e, subtract);
            self.n = sum;
            self.neg ^= reverse;
            self.e = self.e.min(e);
            return;
        }
        self.align(e);
        let scaled;
        let n = if e > self.e {
            scaled = n.scale((e - self.e) as usize);
            &scaled
        } else {
            n
        };
        self.n = if !subtract {
            self.n.add(n)
        } else if self.n < *n {
            self.neg = neg;
            n.sub(&self.n)
        } else {
            self.n.sub(n)
        };
    }

    /// Add a bin at the finer of the two exponents.
    fn merge(&mut self, b: Self) {
        if self.n == Small(0) {
            self.n = b.n;
            self.neg = b.neg;
            self.e = b.e;
        } else if b.n != Small(0) {
            self.add(b.neg, &b.n, b.e);
        }
        self.high = self.high.max(b.high);
    }

    /// Highest occupied decimal position.
    const fn top(&self) -> i64 {
        self.e + self.n.digits() as i64 - 1
    }
}

/// Exact signed sum with a separately tracked preferred exponent.
#[derive(Clone, Debug)]
pub(crate) struct Total {
    /// Bin of the latest term, kept out of the map for repeated scales.
    near: Bin,
    /// Key of the latest bin.
    key: i64,
    /// Remaining bins in increasing exponent order.
    far: BTreeMap<i64, Bin>,
    /// Common exponent of an exact result.
    e: i64,
    /// Greatest input place, independent of cancellation or order.
    high: i64,
    /// Sign mask includes signed zeros.
    signs: u8,
    /// Number of terms.
    count: u64,
}

impl Total {
    /// Start before the first term.
    pub(crate) const fn new() -> Self {
        Self {
            near: Bin::EMPTY,
            key: 0,
            far: BTreeMap::new(),
            e: i64::MAX,
            high: i64::MIN,
            signs: 0,
            count: 0,
        }
    }

    /// Whether every partial sum including this term fits exactly in an
    /// unlimited context. Reserve the carries of all terms counted so far.
    pub(crate) fn accepts(&self, x: &Decimal) -> bool {
        let limit = MAX_EXPONENT - MAX_PRECISION as i64;
        x.is_finite()
            && x.exp >= -limit
            && x.adjusted() <= limit
            && self.high.max(x.adjusted()) - self.e.min(x.exp) < MAX_PRECISION as i64 - 24
    }

    /// Add an exact term with the default expansion limit.
    pub(crate) fn push(&mut self, x: &Decimal) -> Result<(), ConversionError> {
        self.insert(x, MAX_PRECISION as u64, usize::MAX)
    }

    /// Batch operations can discard distant bins after cancellation.
    pub(super) fn push_sparse(&mut self, x: &Decimal) -> Result<(), ConversionError> {
        self.insert(x, u64::MAX, usize::MAX)
    }

    /// Only occupied bins need dense alignment to the preferred quantum.
    pub(super) fn dense(self, mode: Rounding) -> Result<Decimal, ConversionError> {
        if self
            .active()
            .any(|(_, b)| !fits(b.top().abs_diff(self.e).saturating_add(1)))
        {
            return Err(ConversionError::Range);
        }
        Ok(self.finish(mode))
    }

    /// Check every limit before changing the count, quantum, signs or bins.
    fn insert(&mut self, x: &Decimal, digits: u64, capacity: usize) -> Result<(), ConversionError> {
        if !x.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        let adjusted = x.adjusted();
        let count = self.checked_count(1, x.exp, adjusted, digits)?;
        let key = bin_key(x.exp);
        if !x.is_zero() && self.occupied() >= capacity && !self.has_bin(key) {
            return Err(ConversionError::Range);
        }
        self.signs |= if x.neg { 2 } else { 1 };
        self.e = self.e.min(x.exp);
        self.high = self.high.max(adjusted);
        self.count = count;
        if x.is_zero() {
            return Ok(());
        }
        let bin = self.bin(key);
        bin.add(x.neg, &x.coeff, x.exp);
        bin.high = bin.high.max(adjusted);
        Ok(())
    }

    /// Select the bin for insertion or merging, keeping only nonzero bins in the map.
    fn bin(&mut self, key: i64) -> &mut Bin {
        if key != self.key {
            let next = self.far.remove(&key).unwrap_or(Bin::EMPTY);
            let last = core::mem::replace(&mut self.near, next);
            let old = core::mem::replace(&mut self.key, key);
            if last.n != Small(0) {
                self.far.insert(old, last);
            }
        }
        &mut self.near
    }

    /// Validate the combined input span, including zeros and canceled terms.
    fn checked_count(
        &self,
        count: u64,
        low: i64,
        high: i64,
        digits: u64,
    ) -> Result<u64, ConversionError> {
        if self.high.max(high).abs_diff(self.e.min(low)) >= digits {
            return Err(ConversionError::Range);
        }
        self.count.checked_add(count).ok_or(ConversionError::Range)
    }

    /// Number of bins containing a nonzero coefficient.
    fn occupied(&self) -> usize {
        self.far.len() + usize::from(self.near.n != Small(0))
    }

    /// The latest bin can be empty after cancellation.
    fn has_bin(&self, key: i64) -> bool {
        if self.key == key {
            self.near.n != Small(0)
        } else {
            self.far.contains_key(&key)
        }
    }

    /// Bins in increasing order, omitting complete cancellation. Raise each
    /// high place to cover every lower bin, whose coefficients can be longer.
    fn bins(&mut self) -> Vec<Bin> {
        let near = core::mem::replace(&mut self.near, Bin::EMPTY);
        self.far.insert(self.key, near);
        let mut high = i64::MIN;
        core::mem::take(&mut self.far)
            .into_values()
            .filter(|b| b.n != Small(0))
            .map(|mut b| {
                high = high.max(b.high);
                b.high = high;
                b
            })
            .collect()
    }

    /// Balanced merging keeps the large products few and equally sized.
    fn join(mut bins: Vec<Bin>) -> Option<Bin> {
        if bins.len() > 1 {
            let high = bins.split_off(bins.len() / 2);
            let mut sum = Self::join(high)?;
            sum.merge(Self::join(bins)?);
            return Some(sum);
        }
        bins.pop()
    }

    /// Return the exact sum at the finest input exponent. Resolve the sign
    /// only after complete cancellation.
    pub(crate) fn finish(mut self, mode: Rounding) -> Decimal {
        if self.signs == 0 {
            return Decimal::ZERO;
        }
        // Nearby scales never leave the first bin.
        let sum = if self.far.is_empty() {
            Some(core::mem::replace(&mut self.near, Bin::EMPTY))
        } else {
            Self::join(self.bins())
        };
        let Some(mut sum) = sum else {
            return self.zero(mode);
        };
        // Zeros set the preferred exponent without populating a bin.
        // Avoid constructing a potentially enormous power of ten for zero.
        if sum.n == Small(0) {
            return self.zero(mode);
        }
        sum.align(self.e);
        Decimal::raw(sum.neg, sum.n, self.e)
    }

    /// As `finish`, for a caller that will round to fewer than `keep` digits.
    ///
    /// A longer sum may instead return at least `keep` leading digits. If
    /// the discarded tail is nonzero then two more digits place the value
    /// strictly inside the interval that contains the exact sum, on the
    /// correct side of the last retained digit. No boundary with fewer
    /// than `keep` digits lies in that interval. The exponent keeps the
    /// parity of the finest input so a square root can halve it.
    pub(crate) fn leading(mut self, keep: usize, mode: Rounding) -> Decimal {
        let keep = keep as i64;
        if self.signs == 0 {
            return Decimal::ZERO;
        }
        if self.high - self.e < keep.saturating_add(2 * WIDTH) {
            return self.finish(mode);
        }
        // Each bin is below count*10^(high+1), as is a sum of bins.
        let carry = i64::from(self.count.ilog10()) + 2;
        let mut bins = self.bins();
        let Some(mut sum) = bins.pop() else {
            return self.zero(mode);
        };
        loop {
            // Leave at least keep digits above the cut, whatever the
            // estimate of the leading digit and a borrow remove.
            let cut = (sum.top() - keep - 4).max(self.e);
            let cut = cut - (cut - self.e).rem_euclid(2);
            let apart = bins.last().is_none_or(|b| b.high + carry <= cut.min(sum.e));
            if sum.n != Small(0) && apart {
                let (sign, e) = (Self::tail(bins, carry), sum.e.min(cut));
                sum.align(e);
                return if sign.is_eq() {
                    Decimal::raw(sum.neg, sum.n, e)
                } else {
                    // The tail can move the leading value either toward
                    // or away from zero, but cannot change its sign.
                    let n = sum.n.scale(2);
                    let n = if sum.neg == sign.is_lt() {
                        n.add(&Small(1))
                    } else {
                        n.sub(&Small(1))
                    };
                    Decimal::raw(sum.neg, n, e - 2)
                };
            }
            let Some(next) = bins.pop() else {
                return self.zero(mode);
            };
            sum.merge(next);
        }
    }

    /// Sign of a sum of bins, aligning only those that may cancel.
    fn tail(mut bins: Vec<Bin>, carry: i64) -> Ordering {
        let Some(mut sum) = bins.pop() else {
            return Ordering::Equal;
        };
        loop {
            let apart = bins.last().is_none_or(|b| b.high + carry <= sum.e);
            if sum.n != Small(0) && apart {
                return if sum.neg {
                    Ordering::Less
                } else {
                    Ordering::Greater
                };
            }
            let Some(next) = bins.pop() else {
                return Ordering::Equal;
            };
            sum.merge(next);
        }
    }

    /// Restore the preferred sign and exponent after exact cancellation.
    fn zero(&self, mode: Rounding) -> Decimal {
        sum_zero(self.signs, self.e, mode)
    }
}

/// Zero with the common quantum and the sign implied by the input signs.
fn sum_zero(signs: u8, e: i64, mode: Rounding) -> Decimal {
    let neg = signs == 2 || (signs == 3 && mode == Rounding::Floor);
    Decimal::raw(neg, Small(0), e)
}

/// Sum in order with the result of repeated exact addition.
pub(crate) fn sum<T: Borrow<Decimal>>(terms: impl IntoIterator<Item = T>) -> Decimal {
    let mut terms = terms.into_iter();
    let Some(first) = terms.next() else {
        return Decimal::ZERO;
    };
    let mut sum = first.borrow().clone();
    while let Some(x) = terms.next() {
        let x = x.borrow();
        if sum.exp.abs_diff(x.exp) >= WIDTH as u64 {
            return sparse(sum, x, terms);
        }
        sum += x;
    }
    sum
}

/// Continue a sum from its first gap between scales.
///
/// The gap would make every later addition as long as itself. Hold the
/// terms apart until the end, or until one no longer fits the precision of
/// an exact context and addition must decide the result.
fn sparse<T: Borrow<Decimal>>(
    mut sum: Decimal,
    x: &Decimal,
    terms: impl Iterator<Item = T>,
) -> Decimal {
    let mode = Context::UNLIMITED.rounding;
    let mut total = Total::new();
    let mut add = |sum: &mut Decimal, x: &Decimal| {
        if total.signs == 0 && total.accepts(sum) && total.push(sum).is_err() {
            total = Total::new();
        }
        if total.signs == 0 || !total.accepts(x) || total.push(x).is_err() {
            if total.signs != 0 {
                *sum = core::mem::replace(&mut total, Total::new()).finish(mode);
            }
            *sum = &*sum + x;
        }
    };
    add(&mut sum, x);
    for x in terms {
        add(&mut sum, x.borrow());
    }
    if total.signs == 0 {
        sum
    } else {
        total.finish(mode)
    }
}

/// Reject division errors before rounding, and honor exact contexts.
pub(super) fn ratio(cx: &mut Context, n: Decimal, d: Decimal) -> Result<Decimal, ConversionError> {
    if d.is_zero() {
        return Err(ConversionError::DivisionByZero);
    }
    if cx.exact {
        return n.checked_div_exact(&d).map_err(|e| match e {
            ExactDivisionError::NonTerminating => ConversionError::Inexact,
            ExactDivisionError::Limit => ConversionError::Range,
            ExactDivisionError::NonFinite => ConversionError::NonFinite,
            ExactDivisionError::DivisionByZero => ConversionError::DivisionByZero,
        });
    }
    Ok(cx.div(&n, &d))
}

impl Context {
    /// Finish a sum that will only be divided once and rounded. Multiples
    /// of the divisor by p+1 digits delimit the rounding intervals.
    pub(super) fn dividend(
        &self,
        sum: Total,
        divisor: &Decimal,
    ) -> Result<Decimal, ConversionError> {
        if self.exact {
            sum.dense(self.rounding)
        } else {
            Ok(sum.leading(self.p + divisor.precision() + 4, self.rounding))
        }
    }

    /// Arithmetic mean with an exact intermediate sum.
    ///
    /// # Errors
    ///
    /// Rejects empty or nonfinite samples, excessive exponent spans and
    /// inexact answers in an exact context.
    pub fn mean(&mut self, xs: &[Decimal]) -> Result<Decimal, ConversionError> {
        if xs.is_empty() {
            return Err(ConversionError::Invalid);
        }
        let mut total = Total::new();
        for x in xs {
            total.push_sparse(x)?;
        }
        let count = Decimal::raw(false, Small(xs.len() as u128), 0);
        let sum = self.dividend(total, &count)?;
        ratio(self, sum, count)
    }
}

impl Decimal {
    /// Arithmetic mean in the default context.
    ///
    /// # Errors
    ///
    /// Rejects empty or nonfinite samples and excessive exponent spans.
    pub fn mean(xs: &[Self]) -> Result<Self, ConversionError> {
        Context::DEFAULT.with_rounding(Rounding::HalfEven).mean(xs)
    }
    /// Mean with one rounding to the default context precision.
    ///
    /// # Errors
    ///
    /// Rejects empty or nonfinite samples and excessive exponent spans.
    pub fn mean_round(xs: &[Self], mode: Rounding) -> Rounded<Self> {
        let mut cx = Context::DEFAULT.with_rounding(mode);
        Ok((cx.mean(xs)?, cx.status()))
    }
    /// Exact mean up to the arithmetic precision limit.
    ///
    /// # Errors
    ///
    /// Also rejects nonterminating results.
    pub fn mean_exact(xs: &[Self]) -> Result<Self, ConversionError> {
        let mut cx = Context::UNLIMITED;
        cx.mean(xs)
    }
}

#[cfg(test)]
mod tests {
    use super::Total;
    use crate::{Context, Decimal, Rounding};

    /// Xorshift is enough to vary the shape of a sum.
    fn next(x: &mut u64) -> u64 {
        *x ^= *x << 13;
        *x ^= *x >> 7;
        *x ^= *x << 17;
        *x >> 8
    }

    #[test]
    fn leading_digits_round_like_the_complete_sum() {
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        for round in 0..4000 {
            let mut terms = Vec::new();
            for _ in 0..1 + next(&mut seed) % 8 {
                let digits = [1u128, 9, 10, 5, 50, 95, 999, 10u128.pow(30) - 1];
                let n = digits.get((next(&mut seed) % 8) as usize).unwrap();
                let scales = [0, 3000, -3000, 40, 5];
                let e = scales.get((next(&mut seed) % 5) as usize).unwrap();
                let x = Decimal::raw(
                    next(&mut seed).is_multiple_of(2),
                    crate::Small(*n),
                    e + (next(&mut seed) % 9) as i64,
                );
                // Cancel some of the leading terms completely.
                if next(&mut seed).is_multiple_of(3) {
                    terms.push(-&x);
                }
                terms.push(x);
            }
            let p = 1 + (round % 30);
            for mode in [Rounding::HalfEven, Rounding::Floor, Rounding::Up] {
                let mut x = Context::new(p).unwrap().with_rounding(mode);
                let mut y = x;
                let (mut a, mut b) = (Total::new(), Total::new());
                for x in &terms {
                    a.push(x).unwrap();
                    b.push(x).unwrap();
                }
                let (full, head) = (a.finish(mode), b.leading(p + 1, mode));
                let (full, head) = (x.finish(full, false), y.finish(head, false));
                assert!(full.total_cmp(&head).is_eq(), "{terms:?} p={p} {mode:?}");
                assert_eq!(x.status(), y.status());
            }
        }
    }
}
