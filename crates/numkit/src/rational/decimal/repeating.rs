//! Exact recurring text in a caller-owned byte slice.

use super::{Parts, Wide, compact, digits, divide, extend, short, wide};
use crate::{
    ConversionError::{self, Range},
    Rational32, Rational64, Rational128, Rational256,
    bounded::div_small,
};

/// The first repeating digit follows max(v₂(d), v₅(d)) fractional
/// places. For a reduced fraction, any other prime forces a period.
fn places(d: Wide) -> (usize, bool) {
    let twos = d.trailing_zeros();
    let mut rest = d.wrapping_shr(twos);
    let mut fives = 0;
    while rest != Wide::ONE {
        let (q, r) = div_small(rest, 5);
        if r != 0 {
            break;
        }
        fives += 1;
        rest = q;
    }
    (twos.max(fives), rest == Wide::ONE)
}

/// Emit one fractional digit and retain the new remainder.
const fn advance(r: &mut Wide, d: Wide) -> u8 {
    if d.bit_len() <= 128 {
        let (digit, next) = compact(short(*r), 1, short(d));
        *r = extend(next);
        b'0' + digit as u8
    } else {
        let (digit, next) = wide(*r, 1, d);
        *r = next;
        b'0' + short(digit) as u8
    }
}

/// Once the prefix has been removed the first returning remainder
/// completes the minimal period. Never probe beyond the output budget.
fn period(mut r: Wide, d: Wide, prefix: usize, budget: usize) -> Result<usize, ConversionError> {
    for _ in 0..prefix {
        advance(&mut r, d);
    }
    let initial = r;
    for n in 1..=budget {
        advance(&mut r, d);
        if r == initial {
            return Ok(n);
        }
    }
    Err(Range)
}

/// Size the complete result before touching the buffer. The header
/// and prefix have fixed bounds of 78 and 255 bytes respectively.
fn write(x: Parts, out: &mut [u8]) -> Result<&str, ConversionError> {
    let (mut whole, mut r) = divide(x.n, x.d);
    let (prefix, finite) = places(x.d);
    let integer = digits(whole) as usize;
    let fixed = usize::from(x.neg)
        + integer
        + usize::from(r != Wide::ZERO)
        + prefix
        + if finite { 0 } else { 2 };
    let budget = out.len().checked_sub(fixed).ok_or(Range)?;
    let cycle = if finite {
        0
    } else {
        period(r, x.d, prefix, budget)?
    };
    let result = out.get_mut(..fixed + cycle).ok_or(Range)?;
    let mut bytes = result.iter_mut();
    if x.neg {
        *bytes.next().ok_or(Range)? = b'-';
    }
    let (digits, rest) = bytes
        .into_slice()
        .split_at_mut_checked(integer)
        .ok_or(Range)?;
    for digit in digits.iter_mut().rev() {
        let (q, m) = div_small(whole, 10);
        *digit = b'0' + m as u8;
        whole = q;
    }
    let mut bytes = rest.iter_mut();
    if r != Wide::ZERO {
        *bytes.next().ok_or(Range)? = b'.';
        for _ in 0..prefix {
            *bytes.next().ok_or(Range)? = advance(&mut r, x.d);
        }
        if !finite {
            *bytes.next().ok_or(Range)? = b'(';
            for _ in 0..cycle {
                *bytes.next().ok_or(Range)? = advance(&mut r, x.d);
            }
            *bytes.next().ok_or(Range)? = b')';
        }
    }
    core::str::from_utf8(result).map_err(|_| ConversionError::Invalid)
}

/// All four bounded widths use the same reduced component layout.
macro_rules! repeating {
    ($($t:ident),+) => {$(
        impl $t {
            /// Return the nonrepeating fractional length and whether the
            /// expansion terminates. An integer returns `(0, true)`.
            pub fn decimal_places(self) -> (u64, bool) {
                let (prefix, finite) = places(self.parts().d);
                (prefix as u64, finite)
            }

            /// Write an exact decimal with one minimal period in parentheses.
            /// Returns the written prefix of `out` and leaves the rest untouched.
            /// No allocation or remainder table is needed. Work is linear in
            /// the output length, bounded by the caller's byte capacity.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] without modifying `out` if
            /// the sign, digits and punctuation do not all fit.
            ///
            /// ```
            /// use numkit::Rational64;
            /// let x = Rational64::new(-1, 6)?;
            /// let mut bytes = [0; 7];
            /// assert_eq!(x.decimal_places(), (1, false));
            /// assert_eq!(x.write_repeating_decimal(&mut bytes)?, "-0.1(6)");
            /// # Ok::<(), numkit::ConversionError>(())
            /// ```
            pub fn write_repeating_decimal(self, out: &mut [u8]) -> Result<&str, ConversionError> {
                write(self.parts(),out)
            }
        }
    )+};
}

repeating!(Rational32, Rational64, Rational128, Rational256);
