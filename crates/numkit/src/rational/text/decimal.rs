//! Exact text conversion between finite or recurring decimals and rational values.

use alloc::string::{String, ToString};

use num_bigint::Sign;
use num_integer::Integer;
use num_traits::ToPrimitive;

use super::integer;
use crate::{
    BigInt, BigUint,
    ConversionError::{self, Invalid, Range},
    Rational,
};

/// A nonnegative remainder strictly below a positive denominator.
struct Fraction {
    /// Current residue of the absolute numerator after decimal shifts.
    remainder: BigUint,
    /// Unchanged throughout long division.
    denominator: BigUint,
}

impl Iterator for Fraction {
    type Item = u8;

    fn next(&mut self) -> Option<u8> {
        if self.remainder == BigUint::ZERO {
            return None;
        }
        self.remainder *= 10u8;
        let (digit, rest) = self.remainder.div_rem(&self.denominator);
        self.remainder = rest;
        // The dividend is below ten times the denominator.
        digit.to_u8()
    }
}

impl Rational {
    /// Read an exact decimal, optionally with recurring digits in parentheses
    /// and a signed base-ten exponent. A cycle requires a decimal point.
    /// The input must contain at least one digit before the exponent.
    /// Ordinary `FromStr` continues to accept integers and ratios.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for malformed text and
    /// [`ConversionError::Range`] if the allocator refuses the space to
    /// expand the exponent.
    ///
    /// ```
    /// use numkit::Rational;
    /// assert_eq!(Rational::parse_decimal("1.25e-3")?, Rational::new(1, 800)?);
    /// assert_eq!(Rational::parse_decimal("-0.1(6)")?, Rational::new(-1, 6)?);
    /// assert_eq!(Rational::parse_decimal("0.(9)")?, Rational::ONE);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn parse_decimal(s: &str) -> Result<Self, ConversionError> {
        let super::parse::Input {
            neg,
            whole,
            frac,
            period,
            exp,
        } = super::parse::parse(s, usize::MAX)?;
        // With prefix digits AB and repeating block C, form
        // (AB * (10^len(C) - 1) + C) / (10^len(C) - 1), then place the point.
        let mut n = if whole.is_empty() && frac.is_empty() {
            BigUint::ZERO
        } else {
            integer(&[whole, frac].concat())?
        };

        let mut d = BigUint::from(1u8);
        if !period.is_empty() {
            let cycle = integer(period)?;
            if cycle != BigUint::ZERO {
                d = crate::coeff::ten(period.len()) - 1u8;
                n = n * &d + cycle;
            }
        }
        if n == BigUint::ZERO {
            return Ok(Self::ZERO);
        }
        let shift = exp.checked_sub(frac.len() as isize).ok_or(Range)?;
        if !crate::coeff::fits(shift.unsigned_abs() as u64) {
            return Err(Range);
        }
        if shift > 0 {
            n *= crate::coeff::ten(shift as usize);
        } else if shift < 0 {
            d *= crate::coeff::ten(shift.unsigned_abs());
        }
        let sign = if neg { Sign::Minus } else { Sign::Plus };
        Self::from_ratio(BigInt::from_biguint(sign, n), d)
    }

    /// Parse a decimal for a component width of at most 256 bits. Reject
    /// definite overflow from the position of the leading digit, before
    /// expanding a large exponent.
    pub(super) fn parse_narrow(s: &str) -> Result<Self, ConversionError> {
        let parts = super::parse::parse(s, usize::MAX)?;
        let digits = [parts.whole, parts.frac, parts.period];
        let lead = digits
            .iter()
            .flat_map(|part| part.bytes())
            .position(|c| c != b'0');
        if let Some(lead) = lead {
            // One component is at least 10^(|top|-1), and 10^78 > 2^256.
            let top = parts.exp as i128 + parts.whole.len() as i128 - lead as i128 - 1;
            if top.unsigned_abs() > 79 {
                return Err(Range);
            }
        }
        Self::parse_decimal(s)
    }

    /// Stream fractional digits of the absolute value as integers from 0
    /// through 9. Integers have an empty expansion. A terminating expansion
    /// ends at its last nonzero digit and a recurring expansion never ends.
    ///
    /// ```
    /// use numkit::Rational;
    /// let x = Rational::new(-7, 6)?;
    /// assert!(x.decimal_digits().take(4).eq([1, 6, 6, 6]));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn decimal_digits(&self) -> impl Iterator<Item = u8> + use<> {
        use crate::rational::decimal::{compact_fraction, wide_fraction};

        // Store only the active long-division state. The iterator owns
        // both components and can outlive the original rational.
        enum Stream<C, W> {
            Compact(C),
            Wide(W),
            Large(Fraction),
        }
        let mut stream = match self.bounded() {
            Some(p) if p.n.bit_len() <= 128 && p.d.bit_len() <= 128 => {
                Stream::Compact(compact_fraction(p))
            }
            Some(p) => Stream::Wide(wide_fraction(p)),
            None => {
                let denominator = self.denominator();
                let remainder = self.numerator().magnitude() % &denominator;
                Stream::Large(Fraction {
                    remainder,
                    denominator,
                })
            }
        };
        core::iter::from_fn(move || match &mut stream {
            Stream::Compact(it) => it.next(),
            Stream::Wide(it) => it.next(),
            Stream::Large(it) => it.next(),
        })
    }

    /// Format a decimal exactly, writing one minimal period in parentheses.
    /// `max_digits` bounds all digits including the integer part, since a
    /// period can be almost as long as the denominator is large.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] if the complete expansion through
    /// one period has more than `max_digits` digits.
    ///
    /// ```
    /// use numkit::Rational;
    /// let x = Rational::new(22, 7)?;
    /// assert_eq!(x.to_repeating_decimal(7)?, "3.(142857)");
    /// assert!(x.to_repeating_decimal(6).is_err());
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn to_repeating_decimal(&self, max_digits: usize) -> Result<String, ConversionError> {
        let limit = max_digits;
        if limit == 0 {
            return Err(Range);
        }
        let n = self.numerator();
        let d = self.denominator();
        // 3322/1000 exceeds log2(10). Reject obviously oversized integers
        // before division or formatting, then check the exact digit count.
        let max_bits = (limit as u128 * 3322).div_ceil(1000);
        if u128::from(n.bits().saturating_sub(d.bits())) > max_bits {
            return Err(Range);
        }
        let (whole, remainder) = n.magnitude().div_rem(&d);
        let mut out = whole.to_string();
        let remaining = limit.checked_sub(out.len()).ok_or(Range)?;
        if n.sign() == Sign::Minus {
            out.insert(0, '-');
        }
        if remainder == BigUint::ZERO {
            return Ok(out);
        }
        let (prefix, finite) = self.decimal_places();
        if prefix + u64::from(!finite) > remaining as u64 {
            return Err(Range);
        }
        out.push('.');
        let mut digits = Fraction {
            remainder,
            denominator: d,
        };
        for _ in 0..prefix {
            out.push(char::from(b'0' + digits.next().ok_or(Invalid)?));
        }
        if finite {
            return Ok(out);
        }
        // The denominator of the remaining fraction is now coprime to
        // ten. Its first returning remainder closes the minimal cycle.
        let start = digits.remainder.clone();
        out.push('(');
        for _ in prefix..remaining as u64 {
            out.push(char::from(b'0' + digits.next().ok_or(Invalid)?));
            if digits.remainder == start {
                out.push(')');
                return Ok(out);
            }
        }
        Err(Range)
    }
}
