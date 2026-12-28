//! Decimal rounding by exact comparisons on a rational grid.

use core::cmp::Ordering;

use super::{AlgebraicReal, BigInt, ConversionError, Rational, common_denominator};
use crate::{BigUint, Context, Decimal};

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

/// Numerator and denominator of 10^e. Here |e| ≤ 1,209.
fn ten(e: i32) -> (BigUint, BigUint) {
    let power = BigUint::from(10u8).pow(e.unsigned_abs());
    if e < 0 {
        (BigUint::ONE, power)
    } else {
        (power, BigUint::ONE)
    }
}

impl Magnitude<'_> {
    /// Compare |root| with n/d and retain the signed rational in case
    /// of equality. All comparisons obey the public endpoint limit.
    fn compare(&self, n: BigUint, d: &BigUint) -> Result<(Ordering, Rational), ConversionError> {
        let n = BigInt::from(n);
        let q = Rational::from_ratio(if self.negative { -n } else { n }, d.clone())?;
        let order = self.root.try_cmp_rational(&q)?;
        Ok((
            if self.negative {
                order.reverse()
            } else {
                order
            },
            q,
        ))
    }

    /// For any nonzero root, both it and its reciprocal satisfy a
    /// Cauchy bound at most 1 + (2^512 − 1)^2 < 10^309. For the
    /// reciprocal, reverse the polynomial after removing zero roots.
    fn adjusted(&self) -> Result<i32, ConversionError> {
        let (mut lo, mut hi) = (-309, 309);
        while hi - lo > 1 {
            let mid = lo + (hi - lo) / 2;
            let (n, d) = ten(mid);
            if self.compare(n, &d)?.0.is_lt() {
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
    fn locate(&self, n: BigUint, d: BigUint, mut hi: BigUint) -> Result<Position, ConversionError> {
        let mut lo = BigUint::ZERO;
        loop {
            let mid = (&lo + &hi) >> 1usize;
            if mid == lo {
                return Ok(Position::Between(lo));
            }
            let (order, q) = self.compare(&mid * &n, &d)?;
            match order {
                Ordering::Less => hi = mid,
                Ordering::Greater => lo = mid,
                Ordering::Equal => return Ok(Position::Exact(q)),
            }
        }
    }

    /// Clearing the original denominators gives an integer leading
    /// coefficient D of at most 512 + 1,024 bits. The rational root
    /// theorem makes D·root integral exactly for rational roots.
    fn rational(&self, adjusted: i32) -> Result<Position, ConversionError> {
        let coefficients = self.root.polynomial.coefficients();
        let lead = coefficients.first().ok_or(ConversionError::Invalid)?;
        let common = common_denominator(coefficients, AlgebraicReal::MAX_DENOMINATOR_BITS);
        let d = lead.numerator().magnitude() * (common / lead.denominator());
        // D·10^(adjusted+1) is a strict upper bound. Round outward.
        let (a, b) = ten(adjusted + 1);
        let hi = &d * a / b + 1u8;
        self.locate(BigUint::ONE, d, hi)
    }

    /// Produce one guard digit and a true sticky bit, or an exact
    /// fraction. A larger request instead decides rationality.
    fn convert(&self, cx: &mut Context) -> Result<Decimal, ConversionError> {
        let e = self.adjusted()?;
        if cx.exact || cx.precision() > AlgebraicReal::MAX_DECIMAL_PRECISION {
            return Ok(match self.rational(e)? {
                Position::Exact(q) => q.to_decimal(cx),
                Position::Between(_) if cx.exact => cx.invalid(),
                Position::Between(_) => cx.limit(),
            });
        }
        let p = cx.precision() as i32;
        let exponent = e - p;
        let (n, d) = ten(exponent);
        // 10^p ≤ |root| / 10^exponent < 10^(p+1).
        let hi = BigUint::from(10u8).pow(p as u32 + 1);
        Ok(match self.locate(n, d, hi)? {
            Position::Exact(q) => q.to_decimal(cx),
            Position::Between(k) => {
                let prefix = Decimal::from_parts(self.negative, k, i64::from(exponent))?;
                cx.finish(prefix, true)
            }
        })
    }
}

impl AlgebraicReal {
    /// Decimal precision guaranteed for all roots. Larger precisions
    /// remain available when the value is rational.
    pub const MAX_DECIMAL_PRECISION: usize = 900;

    /// Round the exact root once using the context's rounding mode,
    /// exponent limits and clamping. The isolator is unchanged.
    /// Rational results use the conventions of [`Rational::to_decimal`].
    ///
    /// An irrational root in [`Context::UNLIMITED`] returns a quiet NaN
    /// and raises [`INVALID_OPERATION`](crate::Status::INVALID_OPERATION).
    /// A finite precision above [`Self::MAX_DECIMAL_PRECISION`] for an
    /// irrational root returns a quiet NaN and raises
    /// [`INSUFFICIENT_STORAGE`](crate::Status::INSUFFICIENT_STORAGE).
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
