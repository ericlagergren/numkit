//! Integer-order Bessel functions of the first kind on a bounded real domain.

use crate::{Context, ConversionError, Decimal, Interval, Operand, Rounding, Status};

/// Bound the forward recurrence beyond the power series domain.
const WAVE_ORDER: u32 = 256;
/// Preserve the supported order range of the blocked leading product.
const ORDER: u32 = 1_539_948;
/// Reserve the original rounding margin after allowing for series growth.
pub(super) const GUARD: usize = 48;
/// Preserve the scalar series domain, independently of precision.
const ARGUMENT: usize = 928;

/// For k ≥ 3x, (x/2)^(2k)/(k!)² < (3x/(2k))^(2k) ≤ 4^(-k).
/// At k ≥ 2(p+8) this is below 10^(-p-8). Higher orders only
/// reduce the ratio to the leading term.
pub(super) const fn term_bound(argument: usize, work: usize) -> u32 {
    let size = 3 * argument;
    let digits = 2 * (work + 8);
    let bound = if size > digits { size } else { digits };
    assert!(bound <= u32::MAX as usize);
    bound as u32
}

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

/// Enclose (u/2)^m / m! for a large order. All factors are positive.
/// Round the denominator in the opposite direction to the numerator.
/// Each exact block fits u128 and each running product uses p digits.
fn leading(mut c: Context, u: &Decimal, m: u32) -> Decimal {
    let mut power = c.div(u, &Decimal::from(2));
    let mut numerator = Decimal::ONE;
    let mut n = m;
    while n != 0 {
        if n % 2 == 1 {
            numerator = c.mul(&numerator, &power);
        }
        n /= 2;
        if n != 0 {
            power = c.mul(&power, &power);
        }
    }
    let mut reverse = c.with_rounding(if c.rounding == Rounding::Floor {
        Rounding::Ceiling
    } else {
        Rounding::Floor
    });
    let mut block = 1u128;
    let mut denominator = Decimal::ONE;
    for k in 2..=m {
        if let Some(product) = block.checked_mul(u128::from(k)) {
            block = product;
        } else {
            denominator = reverse.mul(&denominator, &Decimal::from(block));
            block = u128::from(k);
        }
    }
    denominator = reverse.mul(&denominator, &Decimal::from(block));
    c.div(&numerator, &denominator)
}

/// Positive magnitudes are computed twice with directed rounding.
struct Side {
    /// All arithmetic on this side uses one fixed rounding direction.
    c: Context,
    /// Current term magnitude with the power of ten from x^m factored out.
    term: Decimal,
    /// Bound on |x|²/4.
    ratio: Decimal,
    /// Signed partial sum.
    sum: Decimal,
}

impl Side {
    /// For |x| = u 10^a, start with (u/2)^m / m!. Factoring out
    /// 10^(am) keeps the leading term normal even for tiny arguments.
    fn new(mut c: Context, u: &Decimal, m: u32) -> Self {
        let u = c.round(u);
        let term = if m > WAVE_ORDER {
            leading(c, &u, m)
        } else {
            let mut term = Decimal::ONE;
            for i in 1..=m {
                term = c.mul_div(&term, &u, &Decimal::from(2 * i));
            }
            term
        };
        Self {
            c,
            sum: term.clone(),
            term,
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
fn series(
    x: &Decimal,
    m: u32,
    modified: bool,
    size: usize,
    p: usize,
) -> Option<(Decimal, Decimal, bool)> {
    let c = Context {
        p,
        ..Context::DEFAULT
    };
    let u = Context::mantissa(x);
    let mut lo = Side::new(c.with_rounding(Rounding::Floor), &u, m);
    let mut hi = Side::new(c.with_rounding(Rounding::Ceiling), &u, m);

    // Relative correction has known sign and magnitude strictly between
    // zero and x²/2 here. It lies well below either endpoint's last place.
    if 2 * (x.adjusted() + 1) < -(p as i64 + 8) {
        return Some((lo.term, hi.term, true));
    }

    lo.set_ratio(x);
    hi.set_ratio(x);
    let twice = hi.c.mul(&hi.ratio, &Decimal::from(2));
    let cutoff = hi.term.adjusted() - p as i64;
    // The same estimate as term_bound, with a wider index at high
    // precision. Only a directed tail check can accept a result.
    let terms = (3 * size).max(2 * (p + 8));
    for k in 1..=terms as u64 {
        let divisor = Decimal::from(u128::from(k) * (u128::from(k) + u128::from(m)));
        lo.advance(&divisor);
        hi.advance(&divisor);
        let subtract = !modified && k % 2 == 1;
        if hi.term.adjusted() < cutoff && twice <= divisor {
            // Consecutive magnitudes now decrease at least geometrically
            // with ratio 1/2. For J the alternating tail also has the
            // sign of its first omitted term and no larger magnitude.
            if modified {
                let tail = hi.c.mul(&hi.term, &Decimal::from(2));
                hi.sum = hi.c.add(&hi.sum, &tail);
            } else if subtract {
                lo.sum = lo.c.sub(&lo.sum, &hi.term);
            } else {
                hi.sum = hi.c.add(&hi.sum, &hi.term);
            }
            return Some((lo.sum, hi.sum, false));
        }
        if subtract {
            lo.sum = lo.c.sub(&lo.sum, &hi.term);
            hi.sum = hi.c.sub(&hi.sum, &lo.term);
        } else {
            lo.sum = lo.c.add(&lo.sum, &lo.term);
            hi.sum = hi.c.add(&hi.sum, &hi.term);
        }
    }
    None
}

/// A convergent enclosure when the asymptotic remainder is too wide.
pub(super) fn wave_series(
    x: &Decimal,
    m: u32,
    size: usize,
    p: usize,
) -> Result<Interval<Decimal>, ConversionError> {
    let p = p + size.div_ceil(2);
    if p > Context::MAX_PRECISION || !crate::coeff::fits(p as u64) {
        return Err(ConversionError::Range);
    }
    let (mut lo, mut hi, _) = series(x, m, false, size, p).ok_or(ConversionError::Range)?;
    let scale = x.adjusted() * i64::from(m);
    lo.exp += scale;
    hi.exp += scale;
    Interval::new(lo, hi)
}

mod zeros;

impl Context {
    /// Integer-order Bessel function of the first kind Jₙ(x).
    /// For 0 < |x| ≤ 928 the power series accepts |n| ≤ 1,539,948.
    /// Larger finite arguments use a Hankel expansion or a convergent
    /// series for |n| ≤ 256 and adjusted exponents through 1,572,864.
    /// Exceeding a limit or failing to
    /// resolve cancellation or rounding returns NaN with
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
    /// For finite nonzero arguments the limits are |n| ≤ 1,539,948, |x| ≤ 928
    /// and finite requested precision.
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
        if m > ORDER || self.exact {
            return self.limit();
        }

        let Some(size) = argument_ceiling(&x, ARGUMENT) else {
            if !modified && m <= WAVE_ORDER {
                return self.large_bessel(&x, m, false, neg);
            }
            return self.limit();
        };
        // If |x| < 1, either series is bounded in magnitude by 2|x|^m.
        // Check this before narrowing the scale to the stored exponent.
        let scale = i128::from(x.adjusted()) * i128::from(m);
        if scale + i128::from(m) < i128::from(self.etiny()) - 2 {
            return self.extreme(neg, false);
        }

        let Some(mut p) = self.places(GUARD - 32 + size.div_ceil(2)) else {
            return self.limit();
        };
        loop {
            let Some((lo, hi, tiny)) = series(&x, m, modified, size, p) else {
                return self.limit();
            };
            // Round both endpoints separately. Near a root, substantial
            // cancellation may require another pass at higher precision.
            let round = |mut v: Decimal| {
                let mut out = *self;
                out.clear_status();
                v.exp += scale as i64;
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
                && flags == other
                && a.total_cmp(&b).is_eq()
                && (tiny || a <= left || a >= right)
            {
                self.raise(flags);
                return a;
            }
            let Some(next) = super::finer(p) else {
                return self.limit();
            };
            p = next;
        }
    }
}
