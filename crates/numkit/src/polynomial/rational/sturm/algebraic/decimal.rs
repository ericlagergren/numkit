//! Decimal rounding by exact comparisons on a rational grid.

use core::cmp::Ordering;

use num_integer::Integer;

use super::{AlgebraicReal, BigInt, ConversionError, Rational, common_denominator};
use crate::{BigUint, Context, Decimal, coeff};

/// A nonzero root searched by magnitude.
struct Magnitude<'a> {
    /// The original, signed value.
    root: &'a AlgebraicReal,
    /// Whether to reflect candidates and their order.
    negative: bool,
}

/// Position on a positive rational grid.
enum Position {
    /// Exact signed value, with the fraction in lowest terms.
    Exact(Rational),
    /// Strictly between this index and its successor.
    Between(BigUint),
}

/// Numerator and denominator of 10^e. Here |e| ≤ Context::MAX_PRECISION + 309,
/// which fits usize on both 32- and 64-bit targets.
fn ten(e: i64) -> (BigUint, BigUint) {
    let power = coeff::ten(e.unsigned_abs() as usize);
    if e < 0 {
        (BigUint::ONE, power)
    } else {
        (power, BigUint::ONE)
    }
}

impl Magnitude<'_> {
    /// Reflect a signed comparison into the magnitude coordinate.
    const fn order(&self, order: Ordering) -> Ordering {
        if self.negative {
            order.reverse()
        } else {
            order
        }
    }

    /// Return ±10^e with the sign of the root.
    fn decade(&self, e: i64) -> Result<Rational, ConversionError> {
        let (n, d) = ten(e);
        let n = BigInt::from(n);
        Rational::from_ratio(if self.negative { -n } else { n }, d)
    }

    /// For any nonzero root, both it and its reciprocal satisfy a
    /// Cauchy bound at most 1 + (2^512 − 1)^2 < 10^309. For the
    /// reciprocal, reverse the polynomial after removing zero roots.
    fn adjusted(&self) -> Result<i64, ConversionError> {
        let (mut lo, mut hi) = (-309, 309);
        while hi - lo > 1 {
            let mid = lo + (hi - lo) / 2;
            if self.order(self.root.compare_at(&self.decade(mid)?)).is_lt() {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        Ok(lo)
    }

    /// Locate the magnitude on the grid k·n/d, with a strict upper
    /// index. Equality returns the signed fraction for exact handling
    /// of the preferred exponent, trailing zeros and status flags.
    fn locate(&self, e: i64, n: BigUint, d: BigUint) -> Result<Position, ConversionError> {
        // Only scale endpoints within the root's decade.
        let (lower, upper) = if self.negative {
            (&self.root.upper, &self.root.lower)
        } else {
            (&self.root.lower, &self.root.upper)
        };
        let start = self.decade(e)?;
        let end = self.decade(e + 1)?;
        // The actual isolator is strict, so we can floor its lower
        // index. The decade start might equal the root, so use the
        // greatest index strictly below it when clipping there.
        let mut lo = if self.order(lower.cmp(&start)).is_lt() {
            (start.numerator().magnitude() * &d - 1u8) / (start.denominator() * &n)
        } else {
            lower.numerator().magnitude() * &d / (lower.denominator() * &n)
        };
        let upper = if self.order(upper.cmp(&end)).is_gt() {
            &end
        } else {
            upper
        };
        let mut hi = (upper.numerator().magnitude() * &d).div_ceil(&(upper.denominator() * &n));
        // Every index strictly between lo and hi lies inside the
        // original isolator. The square-free factor decides its sign.
        let d = BigInt::from(d);
        loop {
            let mid = (&lo + &hi) >> 1usize;
            if mid == lo {
                return Ok(Position::Between(lo));
            }
            let num = BigInt::from(&mid * &n);
            let num = if self.negative { -num } else { num };
            match self.order(self.root.compare_inside(&num, &d)) {
                Ordering::Less => hi = mid,
                Ordering::Greater => lo = mid,
                Ordering::Equal => {
                    return Ok(Position::Exact(Rational::from_ratio(
                        num,
                        d.into_parts().1,
                    )?));
                }
            }
        }
    }

    /// Clearing the original denominators gives an integer leading
    /// coefficient D of at most 512 + 1,024 bits. The rational root
    /// theorem makes D·root integral exactly for rational roots.
    fn rational(&self, adjusted: i64) -> Result<Position, ConversionError> {
        let coefficients = self.root.polynomial.coefficients();
        let lead = coefficients.first().ok_or(ConversionError::Invalid)?;
        let common = common_denominator(coefficients, AlgebraicReal::MAX_DENOMINATOR_BITS);
        let d = lead.numerator().magnitude() * (common / lead.denominator());
        self.locate(adjusted, BigUint::ONE, d)
    }

    /// Produce one guard digit and a true sticky bit, or an exact
    /// fraction. For large requests first try the smaller rational
    /// grid so a short terminating result needs no precision-sized power.
    fn convert(&self, cx: &mut Context) -> Result<Decimal, ConversionError> {
        let e = self.adjusted()?;
        let p = cx.precision();
        if cx.exact || p > AlgebraicReal::MAX_DECIMAL_PRECISION {
            match self.rational(e)? {
                Position::Exact(q) => return Ok(q.to_decimal(cx)),
                Position::Between(_) if cx.exact => return Ok(cx.invalid()),
                Position::Between(_) => {}
            }
        }
        // Context::MAX_PRECISION leaves room for the guard digit
        // and for subtracting p from a signed exponent in [−309, 308].
        let exponent = e - p as i64;
        let (n, d) = ten(exponent);
        // 10^p ≤ |root| / 10^exponent < 10^(p+1).
        Ok(match self.locate(e, n, d)? {
            Position::Exact(q) => q.to_decimal(cx),
            Position::Between(k) => {
                let prefix = Decimal::from_parts(self.negative, k, exponent)?;
                cx.finish(prefix, true)
            }
        })
    }
}

impl AlgebraicReal {
    /// Historical precision limit. Above this threshold the converter
    /// checks for rational roots before building the decimal grid.
    pub const MAX_DECIMAL_PRECISION: usize = 900;

    /// Round the exact root once using the context's rounding mode,
    /// exponent limits and clamping. The isolator is unchanged.
    /// Rational results use the conventions of [`Rational::to_decimal`].
    ///
    /// An irrational root in [`Context::UNLIMITED`] returns a quiet NaN
    /// and raises [`INVALID_OPERATION`](crate::Status::INVALID_OPERATION).
    /// Finite requests use the context precision. The number of exact
    /// comparisons grows linearly with precision, and large integer
    /// operations can exhaust memory. Limit untrusted requests.
    ///
    /// ```
    /// use numkit::{AlgebraicReal, Context, Rational as Q, RationalPolynomial as P, Rounding};
    /// let p = P::new([1, 0, -2].map(Q::from_integer));
    /// let x = AlgebraicReal::new(p, Q::ONE..=Q::from_integer(2))?;
    /// let mut down = Context::new(6)?.with_rounding(Rounding::Floor);
    /// let mut up = down.with_rounding(Rounding::Ceiling);
    /// assert_eq!(x.to_decimal(&mut down).to_string(), "1.41421");
    /// assert_eq!(x.to_decimal(&mut up).to_string(), "1.41422");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn to_decimal(&self, cx: &mut Context) -> Decimal {
        if self.lower == self.upper {
            return self.lower.to_decimal(cx);
        }
        let sign = self.compare_at(&Rational::ZERO);
        if sign.is_eq() {
            return Rational::ZERO.to_decimal(cx);
        }
        let magnitude = Magnitude {
            root: self,
            negative: sign.is_lt(),
        };
        magnitude.convert(cx).unwrap_or_else(|_| cx.limit())
    }
}
