//! Integer-order Bessel functions of the first kind.

use super::{certified_exp, finer, oscillatory, probability};
use crate::{Context, ConversionError, Decimal, Interval, Operand, Rounding, Status, coeff::fits};

/// Reserve the original rounding margin after allowing for series growth.
pub(super) const GUARD: usize = 48;
mod large;
mod zeros;

/// Check the positive finite argument before any conversion, including
/// sparse inputs far beyond machine integer range.
pub(super) fn argument_ceiling(x: &Decimal, limit: usize) -> Option<usize> {
    if *x > Decimal::from(limit) {
        return None;
    }
    if x.adjusted() < 0 {
        return Some(1);
    }
    let mut exact = Context::UNLIMITED;
    usize::try_from(&exact.ceil(x)).ok()
}

/// Directed finite decimal enclosure.
type Bounds = Interval<Decimal>;

/// The leading factor for |x| = u 10^a, with 10^(am) kept outside.
fn leading(c: &mut Context, u: &Decimal, m: u32) -> Result<Bounds, ConversionError> {
    if m == 0 {
        return Bounds::singleton(Decimal::ONE);
    }
    let u = Bounds::singleton(u.clone())?.round_with(c)?;
    if m as usize <= c.p + 128 {
        // A short product avoids the cost of logarithms.
        let mut term = Bounds::singleton(Decimal::ONE)?;
        for i in 1..=m {
            let divisor = Bounds::singleton(Decimal::from(2 * u64::from(i)))?;
            term = term.mul_with(&u, c)?.div_with(&divisor, c)?;
        }
        return Ok(term);
    }
    let order = Bounds::singleton(Decimal::from(m))?;
    let half = u.div_with(&Bounds::singleton(Decimal::from(2))?, c)?;
    let log = probability::directed_bounds(c, half.as_bounds(), Context::ln_certified)?;
    let factorial = probability::log_gamma(c, &Decimal::from(u64::from(m) + 1))?;
    let log = log.mul_with(&order, c)?.sub_with(&factorial, c)?;
    let (lo, hi) = log.as_bounds();
    let (lo, _) = certified_exp::bounds(lo, c.p + 16).ok_or(ConversionError::Range)?;
    let (_, hi) = certified_exp::bounds(hi, c.p + 16).ok_or(ConversionError::Range)?;
    Bounds::new(lo, hi)?.round_with(c)
}

/// One directed side of the series with its leading factor removed.
struct Side {
    /// Working context with a fixed rounding direction.
    c: Context,
    /// Current normalized term magnitude.
    term: Decimal,
    /// Directed enclosure endpoint for x²/4.
    ratio: Decimal,
    /// Signed partial sum.
    sum: Decimal,
}

impl Side {
    /// Start at the normalized zeroth term.
    const fn new(c: Context) -> Self {
        Self {
            c,
            sum: Decimal::ONE,
            term: Decimal::ONE,
            ratio: Decimal::ZERO,
        }
    }

    /// Round x before squaring so long input coefficients cost at most
    /// one full-width rounding at each working precision.
    fn set_ratio(&mut self, x: &Decimal) {
        let v = self.c.round(x);
        self.ratio = self.c.mul_div(&v, &v, &Decimal::from(4));
    }

    /// Bound the next term's magnitude by a positive recurrence.
    fn advance(&mut self, divisor: &Decimal) {
        self.term = self.c.mul_div(&self.term, &self.ratio, divisor);
    }
}

/// Bound the normalized series, retaining the sign in case J crosses
/// zero. A tail flag in the return value describes a tiny correction.
fn series(x: &Decimal, m: u32, modified: bool, p: usize) -> Option<(Decimal, Decimal, bool)> {
    let mut c = Context {
        p,
        ..Context::DEFAULT
    };
    let leading = leading(&mut c, &Context::mantissa(x), m).ok()?;

    // Relative correction has known sign and magnitude strictly between
    // zero and x²/2 here. It lies well below either endpoint's last place.
    if 2 * (x.adjusted() + 1) < -(p as i64 + 8) {
        let (lo, hi) = leading.into_bounds();
        return Some((lo, hi, true));
    }

    let mut lo = Side::new(c.with_rounding(Rounding::Floor));
    let mut hi = Side::new(c.with_rounding(Rounding::Ceiling));
    lo.set_ratio(x);
    hi.set_ratio(x);
    let twice = hi.c.mul(&hi.ratio, &Decimal::from(2));
    if !twice.is_finite() {
        return None;
    }
    let mut k = 1u64;
    loop {
        let index = u128::from(k);
        let divisor = Decimal::from(index.checked_mul(index + u128::from(m))?);
        lo.advance(&divisor);
        hi.advance(&divisor);
        let subtract = !modified && k % 2 == 1;
        let magnitude = if modified { lo.sum.adjusted() } else { 0 };
        if hi.term.adjusted() < magnitude - p as i64 && twice <= divisor {
            // Consecutive magnitudes decrease at least geometrically
            // with ratio 1/2. For J the alternating tail has the sign
            // of its first omitted term and no larger magnitude.
            if modified {
                let tail = hi.c.mul(&hi.term, &Decimal::from(2));
                hi.sum = hi.c.add(&hi.sum, &tail);
            } else if subtract {
                lo.sum = lo.c.sub(&lo.sum, &hi.term);
            } else {
                hi.sum = hi.c.add(&hi.sum, &hi.term);
            }
            let sums = Bounds::new(lo.sum, hi.sum).ok()?;
            let (lo, hi) = leading.mul_with(&sums, &mut c).ok()?.into_bounds();
            return Some((lo, hi, false));
        }
        if lo
            .c
            .status()
            .intersects(Status::INSUFFICIENT_STORAGE | Status::INVALID_OPERATION)
            || hi
                .c
                .status()
                .intersects(Status::INSUFFICIENT_STORAGE | Status::INVALID_OPERATION)
        {
            return None;
        }
        if subtract {
            lo.sum = lo.c.sub(&lo.sum, &hi.term);
            hi.sum = hi.c.sub(&hi.sum, &lo.term);
        } else {
            lo.sum = lo.c.add(&lo.sum, &lo.term);
            hi.sum = hi.c.add(&hi.sum, &hi.term);
        }
        k = k.checked_add(1)?;
    }
}

/// A convergent enclosure when the asymptotic remainder is too wide.
pub(super) fn wave_series(
    x: &Decimal,
    m: u32,
    size: usize,
    p: usize,
) -> Result<Bounds, ConversionError> {
    let p = p + size.div_ceil(2);
    if p > Context::MAX_PRECISION || !fits(4 * p as u64 + 64) {
        return Err(ConversionError::Range);
    }
    let (lo, hi, _) = series(x, m, false, p).ok_or(ConversionError::Range)?;
    let scale = x
        .adjusted()
        .checked_mul(i64::from(m))
        .ok_or(ConversionError::Range)?;
    scaled(lo, hi, scale)
}

/// Restore a common positive power of ten without rounding.
fn scaled(mut lo: Decimal, mut hi: Decimal, scale: i64) -> Result<Bounds, ConversionError> {
    lo.exp = lo.exp.checked_add(scale).ok_or(ConversionError::Range)?;
    hi.exp = hi.exp.checked_add(scale).ok_or(ConversionError::Range)?;
    Bounds::new(lo, hi)
}

impl Context {
    /// Integer-order Bessel function of the first kind Jₙ(x).
    /// Use a convergent series or a Hankel expansion according to the
    /// argument, order and working precision. Exhausted working storage
    /// or unresolved rounding returns NaN with
    /// [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// J₀(0) = 1. Other orders give zero at the origin. The limit at
    /// infinity is zero. Negating x or n negates the result for odd n,
    /// including the sign of zero.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(10)?;
    /// assert_eq!(cx.bessel_j(0, &Decimal::ONE).to_string(), "0.7651976866");
    /// assert_eq!(cx.bessel_i(0, &Decimal::ONE).to_string(), "1.266065878");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn bessel_j(&mut self, n: i32, x: &impl Operand) -> Decimal {
        self.bessel(n, &x.as_decimal(), false)
    }

    /// Integer-order modified Bessel function of the first kind Iₙ(x).
    /// Use a convergent series or a large-argument expansion. Exhausted
    /// working storage or unresolved rounding returns NaN with
    /// [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// I₀(0) = 1. Other orders give zero at the origin. The limit at
    /// positive infinity is positive infinity. Negating x negates the
    /// result for odd n, including at zero and infinity. Negating n has
    /// no effect.
    pub fn bessel_i(&mut self, n: i32, x: &impl Operand) -> Decimal {
        self.bessel(n, &x.as_decimal(), true)
    }

    /// Reduce the two parity rules to a series at nonnegative arguments.
    fn bessel(&mut self, n: i32, x: &Decimal, modified: bool) -> Decimal {
        if let Some(nan) = self.nan(&[x]) {
            return nan;
        }
        let m = n.unsigned_abs();
        let neg = m % 2 == 1 && (x.neg != (!modified && n < 0));
        if x.is_zero() || x.is_infinite() {
            let value = if x.is_zero() && m == 0 {
                Decimal::ONE
            } else if x.is_infinite() && modified {
                Decimal::INFINITY
            } else {
                Decimal::ZERO
            };
            return self.round(&value.with_sign(neg));
        }
        let x = x.abs();
        if !self.refinable() {
            return self.limit();
        }

        // At small x both series have magnitude below 2|x|^m and J
        // has the leading term's sign. Check before narrowing the scale.
        let scale = i128::from(x.adjusted()) * i128::from(m);
        if scale + i128::from(m) < i128::from(self.etiny()) - 2 {
            return self.extreme(neg, false);
        }
        // At x <= m/2, m! > (m/3)^m bounds the leading factor
        // by (3/4)^m. The normalized sum is bounded by exp(m/16).
        // J is positive up to m by its differential equation.
        if i128::from(m) >= 16 * (2 - i128::from(self.etiny()))
            && x <= Decimal::new(5 * i128::from(m), 1)
        {
            return self.extreme(neg, false);
        }
        if modified && large::overflows(self, &x, m) {
            return self.extreme(neg, true);
        }

        let Some(mut p) = self.places(GUARD - 32) else {
            return self.limit();
        };
        loop {
            if large::available(&x, m, modified, p) {
                let Ok(bounds) = large::evaluate(&x, m, modified, p) else {
                    return self.limit();
                };
                let (lo, hi) = bounds.into_bounds();
                if let Some(y) = oscillatory::project(self, lo, hi, neg) {
                    return y;
                }
                let Some(next) = finer(p) else {
                    return self.limit();
                };
                p = next;
                continue;
            }

            let size = argument_ceiling(&x, Context::MAX_PRECISION);
            // A forward Hankel recurrence is useful in the oscillatory
            // region when the order is comparable to working precision.
            if !modified
                && usize::try_from(m).is_ok_and(|m| m <= 8 * p)
                && size.is_none_or(|size| size > 2 * p)
                && x >= Decimal::from(m)
            {
                return self.large_bessel(&x, m, neg);
            }
            let extra = if modified {
                Some(0)
            } else {
                // Removing the leading factor leaves growth bounded by
                // both exp(x) and exp(x²/(4(m+1))). Allow for cancellation
                // from the smaller of these two bounds.
                let mut up = Context {
                    p: 24,
                    rounding: Rounding::Ceiling,
                    ..Context::DEFAULT
                };
                let half = up.div(&x, &Decimal::from(2));
                let growth = up.mul_div(&half, &half, &Decimal::from(u64::from(m) + 1));
                argument_ceiling(&growth, Context::MAX_PRECISION)
                    .into_iter()
                    .chain(size)
                    .min()
                    .map(|size| size.div_ceil(2))
            };
            let Some(work) = extra
                .and_then(|extra| p.checked_add(extra))
                .filter(|&w| w <= Context::MAX_PRECISION && fits(4 * w as u64 + 64))
            else {
                return self.limit();
            };
            let Ok(scale) = i64::try_from(scale) else {
                return self.limit();
            };
            let Some((lo, hi, tiny)) = series(&x, m, modified, work) else {
                return self.limit();
            };
            let Ok(bounds) = scaled(lo, hi, scale) else {
                return self.limit();
            };
            let (lo, hi) = bounds.into_bounds();
            // Round both endpoints separately. Near a root, substantial
            // cancellation may require another pass at higher precision.
            let round = |mut v: Decimal| {
                let mut out = *self;
                out.clear_status();
                if neg {
                    v = -v;
                }
                let z = if tiny {
                    // For tiny x, J has smaller magnitude than its first
                    // term, and I larger, even at a rounding midpoint.
                    out.near(&v, neg == modified)
                } else {
                    out.round(&v)
                };
                (z, out.status(), v)
            };
            let (a, flags, left) = round(lo);
            let (b, other, right) = round(hi);
            let (left, right) = if neg { (right, left) } else { (left, right) };
            // A rounded point strictly inside the enclosure could be exact.
            // For the tiny branch, near() uses the strict correction sign.
            if flags.contains(Status::INEXACT)
                && !flags.intersects(Status::INSUFFICIENT_STORAGE | Status::INVALID_OPERATION)
                && flags == other
                && a.total_cmp(&b).is_eq()
                && (tiny || a <= left || a >= right)
            {
                self.raise(flags);
                return a;
            }
            let Some(next) = finer(p) else {
                return self.limit();
            };
            p = next;
        }
    }
}
