//! Directed integer enclosures for natural and decimal logarithms.
//! The derivation and work limits are in docs/math/certified-log.md.

mod asinh;
mod base;

use num_integer::Integer;

use super::MATH_PLACES;
use crate::{BigInt, BigUint, Context, Decimal, Status, coeff::ten};

/// Enclose 2 atanh(z) in units of 2^-bits for 0 <= z <= 1/3.
/// Each odd power supplied by the recurrence is low by less than
/// two units, including the first one that rounds to zero.
fn series(mut power: BigUint, next: impl Fn(BigUint) -> BigUint) -> (BigUint, BigUint) {
    let mut lower = BigUint::ZERO;
    let mut terms = 0u32;
    while power != BigUint::ZERO {
        lower += &power / (2 * terms + 1);
        power = next(power);
        terms += 1;
    }
    lower <<= 1usize;
    // Three units per term and three for the geometric tail, doubled.
    let upper = &lower + 6 * (terms + 1);
    (lower, upper)
}

/// For z = 1/d, floor(floor(S/d^k)/d²) = floor(S/d^(k+2)).
/// Dividing by one word keeps the error below one unit and avoids
/// a full-width multiplication for every term of the constants.
fn reciprocal_series(unit: &BigUint, d: u32) -> (BigUint, BigUint) {
    let square = d * d;
    series(unit / d, |power| power / square)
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
    let z = ((&head - &denominator) << bits) / (head + denominator);
    let square = (&z * &z) >> bits;
    let (lo, mut hi) = series(z, |power| (power * &square) >> bits);
    if lost {
        // On [1,10], ln has slope at most one. The omitted mantissa
        // is less than 1/scale, at most two binary fixed-point units.
        hi += 2u8;
    }
    (twos, lo, hi)
}

/// Enclose the result in decimal units of 10^-places. Compute the
/// constants at the same precision as the argument, without tables.
pub(super) fn bounds(x: &Decimal, places: usize, base10: bool) -> (BigInt, BigInt) {
    let scale = ten(places);
    let bits = scale.bits() as usize;
    let unit = BigUint::from(1u8) << bits;
    let k = x.adjusted();
    let (twos, mut lo, mut hi) = reduce(x, places, &scale, bits);
    let (two_lo, two_hi) = if twos != 0 || k != 0 || base10 {
        reciprocal_series(&unit, 3)
    } else {
        (BigUint::ZERO, BigUint::ZERO)
    };
    lo += &two_lo * twos;
    hi += &two_hi * twos;
    let (ten_lo, ten_hi) = if k != 0 || base10 {
        // 10 = 2^3 * 5/4, and (5/4 - 1)/(5/4 + 1) = 1/9.
        let (a, b) = reciprocal_series(&unit, 9);
        (two_lo * 3u8 + a, two_hi * 3u8 + b)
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
    /// Returns a quiet NaN with [`Status::INSUFFICIENT_STORAGE`] if the
    /// enclosure cannot decide rounding within 100,000 working places.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding};
    /// let mut cx = Context::new(5)?.with_rounding(Rounding::Ceiling);
    /// assert_eq!(cx.ln_certified(&Decimal::from(2)).to_string(), "0.69315");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn ln_certified(&mut self, x: &Decimal) -> Decimal {
        self.ln_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::ln_certified`], limiting fractional working places to
    /// `max_precision` (capped at 100,000). Special and exact cases bypass
    /// the budget. Other inputs require at least the context precision.
    pub fn ln_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.certified_log(x, false, max_precision)
    }

    /// Base-ten logarithm, certified for the context's rounding mode.
    /// Powers of ten give the context-rounded integer exponent. Returns
    /// a quiet NaN with [`Status::INSUFFICIENT_STORAGE`] if the enclosure
    /// cannot decide rounding within 100,000 working places.
    pub fn log10_certified(&mut self, x: &Decimal) -> Decimal {
        self.log10_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::log10_certified`], using the same working budget as
    /// [`Self::ln_certified_with_limit`].
    pub fn log10_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.certified_log(x, true, max_precision)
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

        let limit = limit.min(MATH_PLACES);
        if self.exact || limit < self.p {
            return self.limit();
        }
        let mut places = (self.p + 16).min(limit);
        loop {
            let (lo, hi) = bounds(x, places, base10);
            let (a, left) = rounded(*self, lo, places);
            let (b, right) = rounded(*self, hi, places);
            // All remaining results are irrational. Do not let an exact
            // endpoint suppress an inexact or underflow condition.
            if left == right && left.contains(Status::INEXACT) && a.total_cmp(&b).is_eq() {
                self.raise(left);
                return a;
            }
            if places == limit {
                return self.limit();
            }
            places = (2 * places).min(limit);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{BigUint, reciprocal_series};

    #[test]
    fn enclose_log_constants_by_direct_odd_denominators() {
        for bits in (1usize..=128).chain([255, 512, 1024, 4096]) {
            let unit = BigUint::ONE << bits;
            let twice = &unit << 1usize;
            for d in [3u32, 9] {
                let (lo, hi) = reciprocal_series(&unit, d);
                // Independently round each 2S / (k d^k) down, losing
                // less than one unit. Once d^k > 2S the remaining
                // sum is below 1/(1 - 1/d²) < 2 units.
                let mut sum = BigUint::ZERO;
                let mut denom = BigUint::from(d);
                let mut terms = 0u32;
                while denom <= twice {
                    sum += &twice / (&denom * (2 * terms + 1));
                    denom *= d * d;
                    terms += 1;
                }
                assert!(lo <= sum);
                assert!(hi >= sum + terms + 2u8);
            }
        }
    }
}
