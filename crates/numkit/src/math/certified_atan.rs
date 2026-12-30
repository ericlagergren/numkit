//! Integer enclosures for the principal arctangent. The error argument
//! and reference generator are in docs/math/certified-atan.md.

mod arcs;
mod polar;

use num_integer::Integer;
use num_traits::CheckedSub;

use super::{
    constants::{Bounds, circle},
    finer,
};
use crate::{BigUint, Context, Decimal, Small, Status, coeff::ten};

/// Subtract bounds on nonnegative quantities whose exact difference
/// is known to be nonnegative. Coarse bounds can overlap.
fn difference(a: Bounds, b: Bounds) -> Bounds {
    Bounds {
        lo: a.lo.checked_sub(&b.hi).unwrap_or_default(),
        hi: a.hi - b.lo,
    }
}

/// Split a wide angle into reciprocal arguments. Choosing the closest
/// integer q to d/n leaves |qn-d| ≤ n/2, so the next reciprocal is at
/// least 2q²−q+2. The u32 denominator of the split kernel bounds the
/// recursion. If the reduction does not finish, use the ordinary series.
fn reciprocal_angle(n: &BigUint, d: &BigUint, bits: usize) -> Option<Bounds> {
    if *n == BigUint::ZERO || n.bits() + bits as u64 <= d.bits() + 1 {
        // 0 ≤ atan(n/d) ≤ n/d < 4 × 2^(-bits).
        return Some(Bounds {
            lo: BigUint::ZERO,
            hi: BigUint::from(4u8),
        });
    }
    let (q, r) = d.div_rem(n);
    let mut q = u32::try_from(q).ok()?;
    let subtract = (&r << 1usize) <= *n;
    let residual = if subtract {
        r
    } else {
        q = q.checked_add(1)?;
        n - r
    };
    // atan(n/d) = atan(1/q) + atan((qn−d)/(qd+n)).
    let tail = reciprocal_angle(&residual, &(d * q + n), bits)?;
    let (lo, hi) = super::work::reciprocal_series(&BigUint::from(1u8), &q.into(), bits, true)?;
    Some(if subtract {
        difference(Bounds { lo, hi }, tail)
    } else {
        Bounds {
            lo: lo + tail.lo,
            hi: hi + tail.hi,
        }
    })
}

/// Enclose atan(n/d) in units of 1/B for B = 10^w and 0 ≤ n/d ≤ 1/2.
fn series(n: &BigUint, d: &BigUint, scale: &BigUint) -> Bounds {
    if *n == BigUint::ZERO {
        return Bounds {
            lo: BigUint::ZERO,
            hi: BigUint::ZERO,
        };
    }
    // Work in units of 1/D for D = 2^bits > B. Rounding the argument
    // down loses less than one such unit since atan has slope at most 1.
    let bits = scale.bits() as usize;
    // A successful decomposition can be cheaper than a single
    // rational split, even for short decimals such as 0.37.
    if bits >= 4096
        && let Some(Bounds { lo, hi }) = reciprocal_angle(n, d, bits)
            .or_else(|| super::odd::short(n, d, bits, true).map(|(lo, hi)| Bounds { lo, hi }))
            .or_else(|| super::odd::prefix(n, d, bits, true).map(|(lo, hi)| Bounds { lo, hi }))
    {
        return Bounds {
            lo: (lo * scale) >> bits,
            hi: ((hi * scale) >> bits) + 1u8,
        };
    }
    let mut power = (n << bits) / d;
    let square = (&power * &power) >> bits;
    let mut sum = BigUint::ZERO;
    let mut j = 0_u64;
    // The powers decrease by at least a factor of four per step. Each
    // negative term is bounded by its preceding positive term.
    while power != BigUint::ZERO {
        let term = &power / (2 * j + 1);
        if j.is_multiple_of(2) {
            sum += term;
        } else {
            sum -= term;
        }
        power = (power * &square) >> bits;
        j += 1;
    }
    // The power error E starts at 0 for the rounded argument and stays
    // below 2 since E' ≤ E/4 + 1/2 + 1. Each included term and the
    // alternating tail cost at most two units. Widen once for the input
    // and once on the upper side for the conversion back to decimal.
    let error = BigUint::from(2 * j + 3);
    let mid = (sum * scale) >> bits;
    Bounds {
        lo: mid.checked_sub(&error).unwrap_or_default(),
        hi: mid + error + 1_u8,
    }
}

/// Bound t = min(|x|, 1/|x|) on the grid 10^-w, avoiding large shifts
/// even for arguments close to the supported decimal exponent limits.
fn unit(x: &Decimal, w: usize) -> Bounds {
    let a = x.adjusted();
    if a >= w as i64 || a < -(w as i64) {
        return Bounds {
            lo: BigUint::ZERO,
            hi: BigUint::from(1_u8),
        };
    }
    if a < 0 {
        let shift = x.exp + w as i64;
        let (q, tail) = if shift < 0 {
            let (q, tail, _) = x.coeff.discard(-shift, false);
            (q.big(), tail)
        } else {
            (x.coeff.scale(shift as usize).big(), false)
        };
        return Bounds {
            hi: &q + u8::from(tail),
            lo: q,
        };
    }
    // With r retained digits, |x| = (head + tail) × 10^(a+1-r).
    // Here 0 ≤ a < w and 1 ≤ r ≤ w+1, so 1 ≤ w-a-1+r ≤ 2w.
    let r = x.precision().min(w + 1);
    let cut = x.precision() - r;
    let (q, tail, _) = x.coeff.discard(cut as i64, false);
    let head = q.big();
    let n = ten(w - a as usize - 1 + r);
    Bounds {
        lo: &n / (&head + u8::from(tail)),
        hi: n.div_ceil(&head),
    }
}

/// Evaluate the lower endpoint of t, then use the unit slope bound for
/// the entire input width. Use the complementary angle above one.
fn bounds(x: &Decimal, w: usize) -> Bounds {
    if x.is_infinite() {
        return circle(w, 1, 2);
    }
    let angle = unit_angle(unit(x, w), w);
    if x.adjusted() >= 0 {
        difference(circle(w, 1, 2), angle)
    } else {
        angle
    }
}

/// Enclose the angle of t in [0,1] using a lower endpoint and a
/// Lipschitz allowance for the width. Both use the grid 10^-w.
fn unit_angle(t: Bounds, w: usize) -> Bounds {
    let scale = ten(w);
    let mut angle = if (&t.lo << 1usize) <= scale {
        series(&t.lo, &scale, &scale)
    } else {
        // atan(t) = π/4 − atan((1−t)/(1+t)), with ratio below 1/3.
        let small = series(&(&scale - &t.lo), &(&scale + &t.lo), &scale);
        difference(circle(w, 1, 4), small)
    };
    angle.hi += t.hi - t.lo;
    angle
}

/// For u = |x| > 0, atan moves inward and asin moves outward. In
/// either case the correction is positive and less than u³ for u < 1/2.
/// Require it below both the input quantum and the grid at p+2 digits.
/// An off-grid input then stays in the same open cell.
fn tiny(cx: &mut Context, x: &Decimal, inward: bool) -> Option<Decimal> {
    let a = x.adjusted();
    let e = a - cx.p as i64 - 1;
    if 3 * (i128::from(a) + 1) > i128::from(x.exp.min(e)) {
        return None;
    }
    let (q, lost) = if x.exp >= e {
        (x.coeff.scale((x.exp - e) as usize), false)
    } else {
        let (q, tail, _) = x.coeff.discard(e - x.exp, false);
        (q, tail)
    };
    // Even a power of ten retains p+1 digits after the decrement.
    let m = if inward && !lost { q.sub(&Small(1)) } else { q };
    Some(cx.finish(Decimal::raw(x.neg, m, e), true))
}

/// Test both endpoint representations in the destination context.
/// Nonzero arctangents of rationals and the nonzero axis angles are
/// transcendental, so exact endpoints cannot certify the result.
/// A sticky input represents an open cell with an explicit guard digit.
fn decide(
    cx: &mut Context,
    range: Bounds,
    negative: bool,
    exp: i64,
    sticky: bool,
) -> Option<Decimal> {
    let endpoint = |m: BigUint| Decimal::raw(negative, m.into(), exp);
    let mut work = *cx;
    work.clear_status();
    let a = work.finish(endpoint(range.lo), sticky);
    let flags = work.clear_status();
    let b = work.finish(endpoint(range.hi), sticky);
    if flags.contains(Status::INEXACT)
        && !flags.intersects(Status::INSUFFICIENT_STORAGE | Status::INVALID_OPERATION)
        && flags == work.status()
        && a.total_cmp(&b).is_eq()
    {
        cx.raise(flags);
        Some(a)
    } else {
        None
    }
}

impl Context {
    /// Correctly round the principal arctangent in radians using the
    /// context's rounding mode. Infinities give the corresponding signed
    /// limit ±π/2. Working places grow until directed bounds decide the
    /// result and its conditions. Zeros are exact. Other results are
    /// transcendental, so an exact context gives a quiet NaN and raises
    /// only [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding, Status};
    /// let mut cx = Context::new(5)?.with_rounding(Rounding::Floor);
    /// assert_eq!(cx.atan_certified(&Decimal::ONE).to_string(), "0.78539");
    /// assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn atan_certified(&mut self, x: &Decimal) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_zero() {
            return self.round(x);
        }
        if !self.refinable() {
            return self.limit();
        }
        let mut w = self.p + 16;
        if x.is_finite() && x.adjusted() < 0 {
            if let Some(value) = tiny(self, x, true) {
                return value;
            }
            // Otherwise the precision and the digits of x bound this loss.
            w += x.adjusted().unsigned_abs() as usize;
        }
        loop {
            if let Some(value) = decide(self, bounds(x, w), x.neg, -(w as i64), false) {
                return value;
            }
            let Some(next) = finer(w) else {
                return self.limit();
            };
            w = next;
        }
    }
}
