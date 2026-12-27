//! Directed integer enclosures with a shared power-of-two scale.
//! A strict tail bound lets an endpoint equal the rounded result
//! without making its direction ambiguous.

use core::cmp::Ordering;

use num_bigint::BigUint;
use num_integer::Integer;
use num_traits::{One, Zero};

use super::{Binary, Context, Error, MAX_PRECISION, Rounded, zero};

/// Maximum fractional grid precision for transcendental refinement.
/// A near-unit logarithm can need roughly twice the input precision.
pub const MAX_WORK_BITS: u32 = 2 * MAX_PRECISION + 64;

/// Unsigned endpoints in units of 2^-w. All intermediate products
/// are exact before an outward shift or division.
struct Bounds {
    lo: BigUint,
    hi: BigUint,
}

impl Bounds {
    fn point(n: BigUint) -> Self {
        Self {
            lo: n.clone(),
            hi: n,
        }
    }

    fn quotient(n: BigUint, d: &BigUint) -> Self {
        let (lo, rem) = n.div_rem(d);
        let hi = &lo + u32::from(!rem.is_zero());
        Self { lo, hi }
    }

    fn product(&self, other: &Self, w: u32) -> Self {
        let high = &self.hi * &other.hi;
        let sticky = high.trailing_zeros().is_some_and(|n| n < u64::from(w));
        Self {
            lo: (&self.lo * &other.lo) >> w,
            hi: (high >> w) + u32::from(sticky),
        }
    }

    fn divide(&self, d: u32) -> Self {
        let d = BigUint::from(d);
        Self {
            lo: &self.lo / &d,
            hi: self.hi.div_ceil(&d),
        }
    }

    fn add(&mut self, x: &Self) {
        self.lo += &x.lo;
        self.hi += &x.hi;
    }
}

// Reduce |x| by h halvings to z ≤ 1/2. After the current term,
// the remaining positive tail is strictly smaller than that term.
fn exponential(x: &Binary, h: u32, w: u32) -> Bounds {
    let unit = BigUint::one() << w;
    let shift = (h as i32 - x.exponent) as u32;
    let z = Bounds::quotient(&x.significand << w, &(BigUint::one() << shift));
    let mut sum = Bounds::point(unit);
    let mut term = Bounds::point(sum.lo.clone());
    for k in 1..=w + 1 {
        term = term.product(&z, w).divide(k);
        sum.add(&term);
        if term.hi.bits() <= 1 {
            sum.hi += term.hi;
            break;
        }
    }
    // Multiplication by z rounds the upper integer to at most
    // ceil(previous/2), so the loop always reaches one grid unit.
    for _ in 0..h {
        sum = sum.product(&sum, w);
    }
    sum
}

// 2 atanh(n/d) with 0 ≤ n/d ≤ 1/3. Round the powers separately,
// then divide each by its odd denominator. The remaining terms
// after any power sum to less than that power before the factor 2.
fn log_series(n: BigUint, d: BigUint, w: u32) -> Bounds {
    if n.is_zero() {
        return Bounds::point(BigUint::zero());
    }
    let mut power = Bounds::quotient(n << w, &d);
    let square = power.product(&power, w);
    let mut sum = Bounds::point(BigUint::zero());
    for k in 0..=w {
        sum.add(&power.divide(2 * k + 1));
        if power.hi.bits() <= 1 {
            sum.hi += &power.hi;
            break;
        }
        // Even at w=1 the upper square is at most 1/2.
        power = power.product(&square, w);
    }
    Bounds {
        lo: sum.lo << 1u32,
        hi: sum.hi << 1u32,
    }
}

// Use the reciprocal below one. Then |ln x| = k ln 2 + ln(a/b)
// with k ≥ 0 and 1 ≤ a/b < 2, avoiding cancellation at one.
fn logarithm(x: &Binary, leading: i32, w: u32) -> Bounds {
    let s = &x.significand;
    let unit = BigUint::one() << (s.bits() - 1);
    let (a, b, k) = if leading >= 0 {
        (s.clone(), unit, leading as u32)
    } else if s.is_one() {
        (unit, s.clone(), (-leading) as u32)
    } else {
        (unit << 1u32, s.clone(), (-leading - 1) as u32)
    };
    let mut result = log_series(&a - &b, a + b, w);
    if k != 0 {
        let scale = log_series(BigUint::one(), 3u32.into(), w);
        result.lo += scale.lo * k;
        result.hi += scale.hi * k;
    }
    result
}

// The exact answer lies strictly inside the supplied bounds. Equality
// of rounded endpoints determines its rounded value. The sign of the
// rounding error needs a separate comparison with the bounds.
fn agree(
    low: Result<Rounded, Error>,
    high: Result<Rounded, Error>,
) -> Result<Option<Rounded>, Error> {
    let (mut a, b) = match (low, high) {
        (Ok(a), Ok(b)) => (a, b),
        // Only exp can reach the exponent limit. Both endpoints
        // are on the same side of 1, including after reciprocation.
        (Err(Error::Range), Err(Error::Range)) => return Err(Error::Range),
        (Err(Error::Range), _) | (_, Err(Error::Range)) => return Ok(None),
        (Err(e), _) | (_, Err(e)) => return Err(e),
    };
    if a.value != b.value {
        return Ok(None);
    }
    a.relation = if a.relation != Ordering::Greater {
        Ordering::Less
    } else if b.relation != Ordering::Less {
        Ordering::Greater
    } else {
        return Ok(None);
    };
    Ok(Some(a))
}

impl Context {
    fn refine(
        self,
        limit: u32,
        mut eval: impl FnMut(u32) -> Result<Option<Rounded>, Error>,
    ) -> Result<Option<Rounded>, Error> {
        let mut w = limit.min(self.bits + 24);
        loop {
            let result = eval(w)?;
            if result.is_some() || w == limit {
                return Ok(result);
            }
            w = limit.min(w * 2);
        }
    }

    /// Round the natural exponential and certify its direction.
    /// Return `Ok(None)` if the grid budget does not resolve both.
    /// The grid limit must be in 1..=[`MAX_WORK_BITS`].
    /// Values outside the representable exponent range give [`Error::Range`]
    /// once the enclosure proves overflow or underflow.
    pub fn exp(self, x: &Binary, limit: u32) -> Result<Option<Rounded>, Error> {
        if !(1..=MAX_WORK_BITS).contains(&limit) {
            return Err(Error::Precision);
        }
        if x.significand.is_zero() {
            return self.dyadic(false, BigUint::one(), 0).map(Some);
        }
        let leading = x.exponent + x.significand.bits() as i32 - 1;
        if leading >= 15 {
            return Err(Error::Range);
        }
        if leading < -(self.bits as i32) - 2 {
            // |exp(x)-1| < 2|x| < 2^(-bits-1), inside the nearer
            // midpoint at 1. An interior point on the same side of 1
            // has the same rounding and direction in all five modes.
            let scale = self.bits + 2;
            let one = BigUint::one() << scale;
            let sample = if x.negative { one - 1u32 } else { one + 1u32 };
            return self.dyadic(false, sample, -i64::from(scale)).map(Some);
        }
        let h = (leading + 2).max(0) as u32;
        self.refine(limit, |w| {
            let t = exponential(x, h, w);
            if x.negative {
                let reciprocal = |d: &BigUint| self.ratio(false, &BigUint::one(), d, w as i32);
                agree(reciprocal(&t.hi), reciprocal(&t.lo))
            } else {
                agree(
                    self.dyadic(false, t.lo, -i64::from(w)),
                    self.dyadic(false, t.hi, -i64::from(w)),
                )
            }
        })
    }

    /// Round the natural logarithm and certify its direction.
    /// Return `Ok(None)` on unresolved rounding or direction.
    /// The grid limit must be in 1..=[`MAX_WORK_BITS`]. Zero and
    /// negative arguments give [`Error::Domain`].
    pub fn ln(self, x: &Binary, limit: u32) -> Result<Option<Rounded>, Error> {
        if !(1..=MAX_WORK_BITS).contains(&limit) {
            return Err(Error::Precision);
        }
        if x.negative || x.significand.is_zero() {
            return Err(Error::Domain);
        }
        let leading = x.exponent + x.significand.bits() as i32 - 1;
        if leading == 0 && x.significand.is_one() {
            return Ok(Some(zero()));
        }
        self.refine(limit, |w| {
            let t = logarithm(x, leading, w);
            let round = |n| self.dyadic(leading < 0, n, -i64::from(w));
            if leading < 0 {
                agree(round(t.hi), round(t.lo))
            } else {
                agree(round(t.lo), round(t.hi))
            }
        })
    }
}
