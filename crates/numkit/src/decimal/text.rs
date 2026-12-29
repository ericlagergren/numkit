//! Decimal literals, formatting and JSON input.

mod plain;
use alloc::string::String;
use core::{
    fmt::{self, Write},
    str::FromStr,
};

#[cfg(has_allocator_api)]
use crate::allocator::{Allocator, Global};
use crate::{
    Context, ConversionError, Decimal, Kind, MAX_EXPONENT, MAX_PRECISION, ParseError, Small,
    coeff::Coeff,
};

/// Largest absolute stored exponent allowed for an exact literal.
const LITERAL_EXPONENT: u64 = (MAX_EXPONENT + Context::MAX_PRECISION as i64) as u64;

impl FromStr for Decimal {
    type Err = ParseError;

    fn from_str(s: &str) -> Result<Self, ParseError> {
        let x = Self::scan(s)?;
        if x.exp.unsigned_abs() > LITERAL_EXPONENT {
            return Err(ParseError);
        }
        Ok(x)
    }
}

impl Decimal {
    /// Read a numeric string exactly. An exponent too long for an i64
    /// saturates outside every context, so the caller must round the result
    /// or reject it.
    pub(crate) fn scan(s: &str) -> Result<Self, ParseError> {
        Self::scan_in(
            s,
            #[cfg(has_allocator_api)]
            Global,
        )
    }

    /// Parse an exact decimal with inclusive limits on untrusted input.
    ///
    /// Check `max_bytes` before scanning the entire literal, including any
    /// sign, point and exponent. Count all coefficient or NaN payload digits
    /// against `max_digits`, including leading and trailing zeros. Infinities
    /// and NaNs without payloads require no digits.
    ///
    /// Both the written exponent (default zero) and the stored exponent
    /// (written exponent minus fractional digit count) must have magnitude at
    /// most `max_abs_exponent` and at most [`MAX_EXPONENT`] + [`Context::MAX_PRECISION`].
    /// This applies even to signed zeros. Exponent digits count toward the
    /// byte limit only. The adjusted exponent can exceed the supplied limit.
    ///
    /// Check all limits before allocating coefficient storage. Choose limits
    /// suited to later operations, which may need more space than parsing.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] on reaching a value beyond a limit
    /// and [`ConversionError::Invalid`] on malformed syntax. A limit can
    /// reject input before the rest of the syntax is checked.
    ///
    /// ```
    /// use numkit::{ConversionError, Decimal};
    ///
    /// let x = Decimal::parse_with_limits("-0.00e-3", 8, 3, 5)?;
    /// assert_eq!(x.to_string(), "-0.00000");
    /// assert_eq!(Decimal::parse_with_limits("1.20e-3", 8, 3, 4), Err(ConversionError::Range));
    /// # Ok::<(), ConversionError>(())
    /// ```
    pub fn parse_with_limits(
        s: &str,
        max_bytes: usize,
        max_digits: usize,
        max_abs_exponent: u64,
    ) -> Result<Self, ConversionError> {
        if s.len() > max_bytes {
            return Err(ConversionError::Range);
        }
        Self::scan_full(
            s,
            max_digits,
            max_abs_exponent.min(LITERAL_EXPONENT),
            #[cfg(has_allocator_api)]
            Global,
        )
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Decimal) {
    /// Parse exactly, allocating promoted coefficients in `allocator`.
    ///
    /// # Errors
    ///
    /// Returns [`ParseError`] for invalid syntax or an unsupported exponent.
    #[cfg(has_allocator_api)]
    pub fn parse_in(s: &str, allocator: A) -> Result<Self, ParseError> {
        let x = Self::scan_in(s, allocator)?;
        if x.exp.unsigned_abs() > LITERAL_EXPONENT {
            return Err(ParseError);
        }
        Ok(x)
    }

    /// Use the short scanner before collecting arbitrary-precision digits.
    fn scan_in(s: &str, #[cfg(has_allocator_api)] allocator: A) -> Result<Self, ParseError> {
        if let Some((neg, n, exp)) = crate::literal::short_runtime(s) {
            return Ok(Self {
                neg,
                coeff: Small(n),
                exp,
                kind: Kind::Finite,
                #[cfg(has_allocator_api)]
                alloc: allocator,
            });
        }
        Self::scan_full(
            s,
            usize::MAX,
            u64::MAX,
            #[cfg(has_allocator_api)]
            allocator,
        )
        .map_err(|_| ParseError)
    }

    /// Parse with the same limits as [`Decimal::parse_with_limits`].
    ///
    /// # Errors
    ///
    /// Invalid syntax or an input beyond any limit is rejected before allocating.
    #[cfg(has_allocator_api)]
    pub fn parse_with_limits_in(
        s: &str,
        max_bytes: usize,
        max_digits: usize,
        max_abs_exponent: u64,
        allocator: A,
    ) -> Result<Self, ConversionError> {
        if s.len() > max_bytes {
            return Err(ConversionError::Range);
        }
        Self::scan_full(
            s,
            max_digits,
            max_abs_exponent.min(LITERAL_EXPONENT),
            allocator,
        )
    }

    /// Validate the whole literal before collecting any coefficient words.
    fn scan_full(
        s: &str,
        max_digits: usize,
        max_abs_exponent: u64,
        #[cfg(has_allocator_api)] allocator: A,
    ) -> Result<Self, ConversionError> {
        use ConversionError::{Invalid, Range};

        let (neg, kind, s) = crate::literal::parse::prefix(s);
        if kind == Kind::Infinite {
            return Ok(Self {
                neg,
                kind,
                exp: 0,
                coeff: Small(0),
                #[cfg(has_allocator_api)]
                alloc: allocator,
            });
        }
        let mut point = None;
        let mut count = 0usize;
        let mut end = s.len();
        let mut exponent = 0i64;
        for (i, b) in s.bytes().enumerate() {
            match b {
                b'0'..=b'9' if count == max_digits => return Err(Range),
                b'0'..=b'9' => count += 1,
                b'.' if kind == Kind::Finite && point.is_none() => point = Some(count),
                b'e' | b'E' if kind == Kind::Finite => {
                    exponent = crate::literal::parse::exponent(s.get(i + 1..).ok_or(Invalid)?)
                        .map_err(|_| Invalid)?;
                    end = i;
                    break;
                }
                _ => return Err(Invalid),
            }
        }
        if count == 0 && kind == Kind::Finite {
            return Err(Invalid);
        }
        let exp = exponent
            .checked_sub((count - point.unwrap_or(count)) as i64)
            .ok_or(Range)?;
        if exponent.unsigned_abs() > max_abs_exponent || exp.unsigned_abs() > max_abs_exponent {
            return Err(Range);
        }
        // A short coefficient still fits inline when a long exponent or
        // special value prefix ruled out the short scanner on the input.
        let digits = s.get(..end).ok_or(Invalid)?;
        let coeff = if let Some((_, n, _)) = crate::literal::short_runtime(digits) {
            Small(n)
        } else {
            Coeff::read_text(
                digits.as_bytes(),
                count,
                #[cfg(has_allocator_api)]
                allocator.clone(),
            )
            .ok_or(Invalid)?
        };
        Ok(Self {
            neg,
            coeff,
            #[cfg(has_allocator_api)]
            alloc: allocator,
            exp,
            kind,
        })
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Decimal) {
    /// Build the unsigned significand and optional exponent before sign
    /// padding.
    fn render(
        &self,
        scientific: Option<char>,
        precision: Option<usize>,
        engineering: bool,
    ) -> Result<String, fmt::Error> {
        let mut s = String::new();
        if !self.is_finite() {
            s.push_str(match self.kind {
                Kind::Infinite => "Infinity",
                Kind::Quiet => "NaN",
                _ => "sNaN",
            });
            if !matches!(self.coeff, Small(0)) {
                s.push_str(&self.coeff.decimal_string());
            }
            return Ok(s);
        }
        // The formatter supplies the sign. Only explicit precision needs
        // a mutable, unsigned copy for rounding.
        let mut rounded;
        let (digits, exp, zero) = if let Some(p) = precision {
            if p >= Context::MAX_PRECISION {
                return Err(fmt::Error);
            }
            #[cfg(has_allocator_api)]
            {
                rounded = self.clone_in(Global).with_sign(false);
            }
            #[cfg(not(has_allocator_api))]
            {
                rounded = self.abs();
            }
            if scientific.is_some() {
                // Literals can carry exponents outside an arithmetic
                // context. Round only the significand, then restore the
                // original exponent plus any carry from rounding.
                let exp = rounded.exp;
                rounded.exp = 0;
                rounded = Context::new(p + 1).map_err(|_| fmt::Error)?.round(&rounded);
                rounded.exp += exp;
            } else {
                let mut c = Context::UNLIMITED;
                c.exact = false;
                rounded = c.quantize(&rounded, p as i64);
                if !rounded.is_finite() {
                    // A fixed-point expansion would exceed the coefficient limit.
                    return self.render(None, None, false);
                }
            }
            (
                rounded.coeff.decimal_string(),
                rounded.exp,
                rounded.is_zero(),
            )
        } else {
            (self.coeff.decimal_string(), self.exp, self.is_zero())
        };
        let adjusted = exp + digits.len() as i64 - 1;
        let sci = scientific.is_some() || exp > 0 || adjusted < -6 && precision.is_none();
        let mut e = if sci { adjusted } else { 0 };
        if scientific.is_some() && zero {
            e = 0;
        }
        if engineering && sci {
            e = if zero {
                (e + 2).div_euclid(3) * 3
            } else {
                e.div_euclid(3) * 3
            };
        }
        let pos = if scientific.is_some() && zero {
            1
        } else {
            adjusted - e + 1
        };
        let count = digits.len();
        if pos <= 0 {
            s.reserve_exact(2 + (-pos) as usize + count);
            s.push_str("0.");
            s.extend(core::iter::repeat_n('0', (-pos) as usize));
            s.push_str(&digits);
        } else {
            s = digits;
            if pos as usize >= count {
                s.extend(core::iter::repeat_n('0', pos as usize - count));
            } else {
                // Significand digits are ASCII so every offset is a boundary.
                s.insert(pos as usize, '.');
            }
        }
        if let Some(marker) = scientific {
            if let Some(p) = precision {
                let existing = count - 1;
                if p > existing {
                    if existing == 0 {
                        s.push('.');
                    }
                    s.extend(core::iter::repeat_n('0', p - existing));
                }
            }
            write!(s, "{marker}{e}")?;
        } else if sci && (!engineering || e != 0) {
            write!(s, "E{e:+}")?;
        }
        Ok(s)
    }

    /// Returns engineering notation, with an exponent divisible by three.
    pub fn to_engineering_string(&self) -> String {
        let mut s = self.render(None, None, true).unwrap_or_default();
        if self.neg {
            s.insert(0, '-');
        }
        s
    }

    /// Expand a positive exponent in fixed-point notation. The zeros are
    /// only text, so do not build and convert the integer they belong to.
    /// Keep the default padding budget. Use Decimal::write_fixed for larger output.
    fn expand(&self, precision: usize) -> Option<String> {
        if !self.is_finite()
            || self.is_zero()
            || self.exp <= 0
            || precision > MAX_PRECISION
            || self.exp > (MAX_PRECISION - precision) as i64
        {
            return None;
        }
        let mut s = self.coeff.decimal_string();
        let zeros = self.exp as usize;
        s.reserve_exact(zeros + precision + 1);
        s.extend(core::iter::repeat_n('0', zeros));
        if precision > 0 {
            s.push('.');
            s.extend(core::iter::repeat_n('0', precision));
        }
        Some(s)
    }

    /// Apply Rust sign and width options to a decimal representation.
    fn format(&self, f: &mut fmt::Formatter<'_>, marker: Option<char>) -> fmt::Result {
        let s = match f.precision() {
            Some(p) if marker.is_none() => self.expand(p),
            _ => None,
        };
        let s = match s {
            Some(s) => s,
            None => self.render(marker, f.precision(), false)?,
        };
        f.pad_integral(!self.neg, "", &s)
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> fmt::Display for allocated!(A, Decimal) {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        // Write an inline coefficient from a stack buffer. An explicit
        // precision has other limits here than for the bounded types.
        if let Small(n) = self.coeff
            && self.is_finite()
            && f.precision().is_none()
            && let Some(done) = crate::literal::format::plain_short(self.neg, n, self.exp, f, false)
        {
            return done;
        }
        self.format(f, None)
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> fmt::LowerExp for allocated!(A, Decimal) {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.format(f, Some('e'))
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> fmt::UpperExp for allocated!(A, Decimal) {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.format(f, Some('E'))
    }
}

impl Decimal {
    /// Reads a single JSON number or quoted decimal string, preserving every digit.
    /// JSON null maps to None. No intermediate binary floating-point value is used.
    ///
    /// # Errors
    ///
    /// Returns [`ParseError`] for invalid UTF-8, malformed literals or
    /// unsupported JSON values.
    pub fn from_json(input: &[u8]) -> Result<Option<Self>, ParseError> {
        let text = core::str::from_utf8(input)
            .map_err(|_| ParseError)?
            .trim_matches([' ', '\r', '\n', '\t']);
        if text == "null" {
            return Ok(None);
        }
        if let Some(s) = text.strip_prefix('"') {
            let inner = s.strip_suffix('"').ok_or(ParseError)?;
            if !inner.contains('\\') {
                return inner.parse().map(Some);
            }

            // Valid decimal literals are ASCII, so the only possible escapes
            // in a valid quoted value are Unicode escapes for ASCII characters.
            let mut decoded = String::with_capacity(inner.len());
            let mut chars = inner.chars();
            while let Some(ch) = chars.next() {
                if ch != '\\' {
                    decoded.push(ch);
                    continue;
                }
                if chars.next() != Some('u') {
                    return Err(ParseError);
                }
                let mut n = 0;
                for _ in 0..4 {
                    n = n * 16
                        + chars
                            .next()
                            .and_then(|c| c.to_digit(16))
                            .ok_or(ParseError)?;
                }
                if n > 127 {
                    return Err(ParseError);
                }
                decoded.push(n as u8 as char);
            }
            return decoded.parse().map(Some);
        }

        // JSON requires a canonical integer part and digits after a point.
        let unsigned = text.strip_prefix('-').unwrap_or(text);
        let bytes = unsigned.as_bytes();
        if !bytes.first().is_some_and(u8::is_ascii_digit)
            || bytes.first() == Some(&b'0') && bytes.get(1).is_some_and(u8::is_ascii_digit)
            || unsigned
                .find('.')
                .is_some_and(|i| !bytes.get(i + 1).is_some_and(u8::is_ascii_digit))
        {
            return Err(ParseError);
        }
        text.parse().map(Some)
    }
}
