//! Directed integer enclosures for natural and decimal logarithms.
//! The derivation and work limits are in docs/math/certified-log.md.

mod asinh;
mod base;
#[cfg(feature = "apb")]
pub(crate) use base::common_power;
pub(super) use base::factors;
mod plus_one;

use num_integer::Integer;

use super::{
    finer,
    work::{atanh_bounds, packed_log_bounds},
};
use crate::{BigInt, BigUint, Context, Decimal, Status, coeff::ten};

/// Enclose 2 atanh(z) in units of 2^-bits for 0 <= z <= 1/3.
/// The supplied integer is floor(z * 2^bits).
fn series(mut power: BigUint, bits: usize) -> (BigUint, BigUint) {
    // The square is low by less than two units. The same bound holds
    // for each successive odd power, including when it reaches zero.
    let square = (&power * &power) >> bits;
    let mut lower = BigUint::ZERO;
    let mut terms = 0u64;
    while power != BigUint::ZERO {
        lower += &power / (2 * terms + 1);
        power = (power * &square) >> bits;
        terms += 1;
    }
    lower <<= 1usize;
    // Three units per term and three for the geometric tail, doubled.
    let upper = &lower + 6 * (terms + 1);
    (lower, upper)
}

/// Bounds for ln(m), where x = m * 10^k with 1 <= m < 10.
/// Return the number of powers of two removed and the remaining logarithm.
fn reduce(x: &Decimal, places: usize, scale: &BigUint, bits: usize) -> (u32, BigUint, BigUint) {
    let digits = x.precision();
    let (head, lost) = if digits > places + 1 {
        let (head, lost, _) = x.coeff.discard((digits - places - 1) as i64, false);
        (head.big(), lost)
    } else {
        (x.coeff.scale(places + 1 - digits).big(), false)
    };
    let mut denominator = scale.clone();
    let mut twos = 0;
    while head >= (&denominator << 1usize) {
        denominator <<= 1usize;
        twos += 1;
    }
    // For y = head/denominator in [1,2), z = (y-1)/(y+1).
    let numerator = &head - &denominator;
    let divisor = &head + &denominator;
    // If z < 2^-floor(bits/16), the ninth odd power is below
    // one unit at these widths. Near one, directly evaluating up
    // to eight terms avoids an unnecessarily wide prefix tree.
    let few_terms = bits >= 4096 && divisor.bits() - numerator.bits() > bits as u64 / 16;
    let (lo, mut hi) = if few_terms {
        series((numerator << bits) / divisor, bits)
    } else if let Some((a, b)) = super::odd::short(&numerator, &divisor, bits, false) {
        (a << 1usize, b << 1usize)
    } else if let Some(pair) = super::odd::prefix(&head, &denominator, bits, false) {
        pair
    } else {
        series((numerator << bits) / divisor, bits)
    };
    if lost {
        // On [1,10], ln has slope at most one. The omitted mantissa
        // is less than 1/scale, at most two binary fixed-point units.
        hi += 2u8;
    }
    (twos, lo, hi)
}

/// Enclose the result in decimal units of 10^-places.
pub(super) fn bounds(x: &Decimal, places: usize, base10: bool) -> (BigInt, BigInt) {
    let scale = ten(places);
    let bits = scale.bits() as usize;
    let k = x.adjusted();
    let (twos, mut lo, mut hi) = reduce(x, places, &scale, bits);
    let two = || {
        packed_log_bounds(bits, false).unwrap_or_else(|| {
            let (a, b) = atanh_bounds(3, bits);
            (a << 1usize, b << 1usize)
        })
    };
    let ln_two = (twos != 0).then(two);
    if let Some((a, b)) = &ln_two {
        lo += a * twos;
        hi += b * twos;
    }
    let (ten_lo, ten_hi) = if k != 0 || base10 {
        packed_log_bounds(bits, true).unwrap_or_else(|| {
            // 10 = 2^3 * 5/4, and (5/4 - 1)/(5/4 + 1) = 1/9.
            let (two_lo, two_hi) = ln_two.unwrap_or_else(two);
            let (a, b) = atanh_bounds(9, bits);
            (two_lo * 3u8 + (a << 1usize), two_hi * 3u8 + (b << 1usize))
        })
    } else {
        (BigUint::ZERO, BigUint::ZERO)
    };

    if base10 {
        // The mantissa logarithm is nonnegative and ln(10) positive.
        let integer = BigInt::from(scale.clone()) * k;
        let lower = lo * &scale / ten_hi;
        let upper = (hi * scale).div_ceil(&ten_lo);
        return (
            &integer + BigInt::from(lower),
            integer + BigInt::from(upper),
        );
    }

    let (a, b) = if k < 0 {
        (ten_hi, ten_lo)
    } else {
        (ten_lo, ten_hi)
    };
    let lower = BigInt::from(lo) + BigInt::from(a) * k;
    let upper = BigInt::from(hi) + BigInt::from(b) * k;
    // Arithmetic right shift takes the floor even for a negative value.
    let scale = BigInt::from(scale);
    ((lower * &scale) >> bits, -(((-upper) * scale) >> bits))
}

/// Round one endpoint in a scratch context. No working flags reach the caller.
fn rounded(mut cx: Context, n: BigInt, places: usize) -> (Decimal, Status) {
    cx.clear_status();
    let mut x = Decimal::from(n);
    x.exp = -(places as i64);
    (cx.finish(x, false), cx.status())
}

impl Context {
    /// Natural logarithm, certified for the context's rounding mode.
    /// Working places grow until directed bounds decide the result and
    /// its conditions. Special values and one are exact. Other results
    /// are transcendental, so an exact context returns a quiet NaN with
    /// [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding};
    /// let mut cx = Context::new(5)?.with_rounding(Rounding::Ceiling);
    /// assert_eq!(cx.ln_certified(&Decimal::from(2)).to_string(), "0.69315");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn ln_certified(&mut self, x: &Decimal) -> Decimal {
        self.ln_certified_with_limit(x, Self::MAX_PRECISION)
    }

    /// As [`Self::ln_certified`] for kernels that bound their own work.
    /// Signal [`Status::INSUFFICIENT_STORAGE`] if `limit` fractional
    /// working places cannot decide the result.
    pub(crate) fn ln_certified_with_limit(&mut self, x: &Decimal, limit: usize) -> Decimal {
        self.certified_log(x, false, limit)
    }

    /// Base-ten logarithm, certified for the context's rounding mode.
    /// Powers of ten give the context-rounded integer exponent. See
    /// [`Self::ln_certified`] for the work and exact contexts.
    pub fn log10_certified(&mut self, x: &Decimal) -> Decimal {
        self.certified_log(x, true, Self::MAX_PRECISION)
    }

    /// Preserve the logarithm domain conventions, then refine until both
    /// the rounded representation and every final condition are determined.
    fn certified_log(&mut self, x: &Decimal, base10: bool, limit: usize) -> Decimal {
        if let Some(nan) = self.nan(&[x]) {
            return nan;
        }
        if x.is_zero() {
            return -Decimal::INFINITY;
        }
        if x.is_sign_negative() {
            return self.invalid();
        }
        if x.is_infinite() {
            return Decimal::INFINITY;
        }
        if *x == Decimal::ONE {
            return self.round(&Decimal::ZERO);
        }
        if base10 && x.is_power_of_ten() {
            return self.round(&Decimal::from(x.adjusted()));
        }

        let limit = limit.min(Self::MAX_PRECISION);
        if !self.refinable() || limit < self.p {
            return self.limit();
        }
        self.refine_log(self.p + 16, limit, |w| Some(bounds(x, w, base10)))
    }

    /// Double the working places until the enclosure decides both the
    /// encoding and the flags. Near −1 the shifted input may need more
    /// places before the first positive lower argument can be established.
    fn refine_log(
        &mut self,
        start: usize,
        limit: usize,
        enclose: impl Fn(usize) -> Option<(BigInt, BigInt)>,
    ) -> Decimal {
        let mut places = start.min(limit);
        loop {
            if let Some((lo, hi)) = enclose(places) {
                let (a, left) = rounded(*self, lo, places);
                let (b, right) = rounded(*self, hi, places);
                // All remaining results are irrational. Do not let an exact
                // endpoint suppress an inexact or underflow condition.
                if left == right && left.contains(Status::INEXACT) && a.total_cmp(&b).is_eq() {
                    self.raise(left);
                    return a;
                }
            }
            let Some(next) = finer(places).filter(|_| places < limit) else {
                return self.limit();
            };
            places = next.min(limit);
        }
    }
}
