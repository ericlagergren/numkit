//! Comparisons and operations on logical operands.

use alloc::vec::Vec;
use core::cmp::Ordering;

#[cfg(feature = "apb")]
use crate::binary::{Context as BinaryContext, Float as BinaryFloat};
use crate::{Context, Decimal, Small, Status, coeff::fits};

/// Shared NaN propagation, signed zero ordering and extremum selection.
macro_rules! comparisons {
    ($cx:ident, $value:ident, $magnitude:ident) => {
        impl $cx {
            /// Compares operands, propagating NaNs.
            pub fn compare(&mut self, x: &$value, y: &$value) -> $value {
                if let Some(n) = self.nan(&[x, y]) {
                    return n;
                }
                $value::from(x.partial_cmp(y).unwrap_or(Ordering::Equal) as i8)
            }

            /// As compare, but signals invalid operation for every NaN.
            pub fn compare_signal(&mut self, x: &$value, y: &$value) -> $value {
                if x.is_nan() || y.is_nan() {
                    self.raise(Status::INVALID_OPERATION);
                }
                self.compare(x, y)
            }

            /// Smaller number, ignoring a single quiet NaN.
            pub fn min(&mut self, x: &$value, y: &$value) -> $value {
                self.select(x, y, false, false)
            }

            /// Larger number, ignoring a single quiet NaN.
            pub fn max(&mut self, x: &$value, y: &$value) -> $value {
                self.select(x, y, true, false)
            }

            /// Smaller magnitude, using numerical order to break ties.
            pub fn min_mag(&mut self, x: &$value, y: &$value) -> $value {
                self.select(x, y, false, true)
            }

            /// Larger magnitude, using numerical order to break ties.
            pub fn max_mag(&mut self, x: &$value, y: &$value) -> $value {
                self.select(x, y, true, true)
            }

            /// Choose an extremum by value or magnitude, breaking ties by total
            /// order.
            fn select(&mut self, x: &$value, y: &$value, max: bool, mag: bool) -> $value {
                if x.is_signaling() || y.is_signaling() || (x.is_nan() && y.is_nan()) {
                    return self.nan(&[x, y]).unwrap_or($value::NAN);
                }
                if x.is_nan() {
                    return self.round(y);
                }
                if y.is_nan() {
                    return self.round(x);
                }
                let c = if mag {
                    x.$magnitude(y).then_with(|| x.total_cmp(y))
                } else {
                    x.total_cmp(y)
                };
                self.round(if c.is_gt() == max { x } else { y })
            }

            /// Adjusted exponent in the native radix.
            pub fn logb(&mut self, x: &$value) -> $value {
                if let Some(n) = self.nan(&[x]) {
                    return n;
                }
                if x.is_infinite() {
                    return $value::INFINITY;
                }
                if x.is_zero() {
                    self.raise(Status::DIVISION_BY_ZERO);
                    return -$value::INFINITY;
                }
                self.round(&x.adjusted().into())
            }
        }
    };
}

comparisons!(Context, Decimal, cmp_mag);
#[cfg(feature = "apb")]
comparisons!(BinaryContext, BinaryFloat, cmp_abs);

impl Context {
    /// Multiplies by ten raised to the integer second operand.
    pub fn scaleb(&mut self, x: &Decimal, y: &Decimal) -> Decimal {
        if let Some(n) = self.nan(&[x, y]) {
            return n;
        }
        let Ok(n) = i64::try_from(y) else {
            return self.invalid();
        };
        if y.exp != 0 || n.unsigned_abs() > 2 * (self.emax as u64 + self.p as u64) {
            return self.invalid();
        }
        if !x.is_finite() {
            return x.clone();
        }
        self.finish(Decimal::raw(x.neg, x.coeff.clone(), x.exp + n), false)
    }

    /// Shifts coefficient digits left for a positive count and right for a negative count.
    pub fn shift(&mut self, x: &Decimal, y: &Decimal) -> Decimal {
        self.move_digits(x, y, false)
    }

    /// Rotates the precision-wide coefficient by a signed count.
    pub fn rotate(&mut self, x: &Decimal, y: &Decimal) -> Decimal {
        self.move_digits(x, y, true)
    }

    /// Shift or rotate a precision-wide window of decimal digits.
    fn move_digits(&mut self, x: &Decimal, y: &Decimal, rotate: bool) -> Decimal {
        if let Some(n) = self.nan(&[x, y]) {
            return n;
        }
        let Ok(n) = i64::try_from(y) else {
            return self.invalid();
        };
        if y.exp != 0 || n.unsigned_abs() > self.p as u64 {
            return self.invalid();
        }
        if x.is_infinite() {
            return x.clone();
        }
        let mut z = x.clone();
        if x.precision() > self.p {
            z.coeff = x.coeff.low(self.p);
        }
        if !rotate && n < 0 {
            z.coeff = z.coeff.discard(-n, false).0;
        } else {
            let k = if rotate {
                n.rem_euclid(self.p as i64)
            } else {
                n
            } as usize;
            if k > 0 {
                let cut = self.p - k;
                let low = z.coeff.low(cut);
                // Only the retained low digits are shifted left. A zero
                // block needs no storage, even for a full-width shift.
                if low != Small(0) && !fits((low.digits() + k) as u64) {
                    return self.limit();
                }
                let shifted = low.scale(k);
                z.coeff = if rotate {
                    shifted.add(&z.coeff.discard(cut as i64, false).0)
                } else {
                    shifted
                };
            }
        }
        z
    }

    /// Digitwise AND of nonnegative logical operands.
    pub fn and(&mut self, x: &Decimal, y: &Decimal) -> Decimal {
        self.logic(x, y, |a, b| a & b)
    }

    /// Digitwise OR.
    pub fn or(&mut self, x: &Decimal, y: &Decimal) -> Decimal {
        self.logic(x, y, |a, b| a | b)
    }

    /// Digitwise exclusive OR.
    pub fn xor(&mut self, x: &Decimal, y: &Decimal) -> Decimal {
        self.logic(x, y, |a, b| a ^ b)
    }

    /// Inverts logical digits within the current precision.
    pub fn invert(&mut self, x: &Decimal) -> Decimal {
        self.logic(x, &Decimal::ZERO, |a, _| a ^ 1)
    }

    /// Logical operands are unsigned, have exponent zero and
    /// contain only decimal digits 0 and 1. The operation is
    /// digitwise. A binary operation on the coefficient would
    /// instead act on its base-two representation.
    fn logic(&mut self, x: &Decimal, y: &Decimal, op: impl Fn(u8, u8) -> u8) -> Decimal {
        let valid = |v: &Decimal| !v.neg && v.exp == 0 && v.is_finite();
        if !valid(x) || !valid(y) {
            return self.invalid();
        }

        // Only invert produces ones in the implicit zero extension. Even
        // 39 ones fit in u128, and no u128 has more than 39 decimal digits.
        let extend = op(0, 0) != 0;
        if let (&Small(mut a), &Small(mut b)) = (&x.coeff, &y.coeff)
            && (!extend || self.p <= 39)
        {
            let mut result = 0;
            let mut place = 1;
            let mut i = 0;
            while a != 0 || b != 0 || (extend && i < self.p) {
                let (u, v) = ((a % 10) as u8, (b % 10) as u8);
                // Validate even the high digits discarded by precision.
                if u > 1 || v > 1 {
                    return self.invalid();
                }
                if i < self.p {
                    result += place * u128::from(op(u, v));
                }
                a /= 10;
                b /= 10;
                i += 1;
                if i < 39 {
                    place *= 10;
                }
            }
            return Decimal::from(result);
        }

        // Limb boundaries already line up at the units digit. Validate
        // every input word, even when the precision drops the whole word.
        let a = x.coefficient_limbs();
        let b = y.coefficient_limbs();
        let (a, b) = (a.as_slice(), b.as_slice());
        let width = if extend {
            self.p
        } else {
            self.p.min(x.precision().max(y.precision()))
        };
        let count = width.div_ceil(19);
        let mut words = Vec::new();
        if width > 39 && words.try_reserve_exact(count).is_err() {
            // Invalid logical operands take precedence over a failure
            // to allocate the precision-wide result of invert.
            if x.iter_digits()
                .chain(y.iter_digits())
                .any(|digit| digit > 1)
            {
                return self.invalid();
            }
            return self.limit();
        }
        let mut inline = 0u128;
        for i in 0..count.max(a.len()).max(b.len()) {
            let mut u = a.get(i).copied().unwrap_or(0);
            let mut v = b.get(i).copied().unwrap_or(0);
            let keep = width.saturating_sub(i * 19).min(19);
            if keep == 0 {
                // Outside the precision, test two digits per division.
                for mut n in [u, v] {
                    while n != 0 {
                        if !matches!(n % 100, 0 | 1 | 10 | 11) {
                            return self.invalid();
                        }
                        n /= 100;
                    }
                }
                continue;
            }
            let mut word = 0u64;
            let mut place = 1;
            for j in 0..19 {
                let (p, q) = ((u % 10) as u8, (v % 10) as u8);
                if p > 1 || q > 1 {
                    return self.invalid();
                }
                if j < keep {
                    word += u64::from(op(p, q)) * place;
                }
                u /= 10;
                v /= 10;
                place *= 10;
            }
            if width <= 39 {
                inline += u128::from(word) * 10u128.pow((19 * i) as u32);
            } else {
                words.push(word);
            }
        }
        if width <= 39 {
            return Decimal::from(inline);
        }
        Decimal::raw(false, crate::Coeff::pack(words), 0)
    }
}
