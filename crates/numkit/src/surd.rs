//! Exact real values of the form a + b√d with rational components.
//!
//! Simplify rational roots before combining terms. An operation requiring
//! independent radicals exceeds this representation. Callers can switch to
//! outward decimal enclosures when they need a numerical bound.

use core::ops::Neg;

#[cfg(feature = "apd")]
use crate::{Context, Decimal, FloatContext, Interval};
use crate::{
    ConversionError, Rational,
    operators::{accumulate, check, operators},
};

mod biquadratic;
pub use biquadratic::Biquadratic;

/// An exact real number `a + b√d` with rational coefficients and `d >= 0`.
///
/// Store the magnitude of the irrational term as `√(b²d)`, with a separate sign.
/// Rational square roots are folded into the constant. This makes equality and
/// hashing independent of the choice of radicand without integer factorization.
///
/// ```
/// use numkit::{QuadraticSurd, Rational};
/// let two = Rational::from_integer(2);
/// let x = QuadraticSurd::sqrt(two.clone())?;
/// assert_eq!(x.checked_mul(&x)?, QuadraticSurd::from(two));
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[must_use]
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct QuadraticSurd {
    /// Rational part.
    a: Rational,
    /// Square of the irrational term, zero or a positive nonsquare.
    q: Rational,
    /// Whether the radical is subtracted. Always false when q is zero.
    subtract: bool,
}

impl From<Rational> for QuadraticSurd {
    fn from(a: Rational) -> Self {
        Self {
            a,
            q: Rational::ZERO,
            subtract: false,
        }
    }
}

impl Neg for QuadraticSurd {
    type Output = Self;
    fn neg(mut self) -> Self {
        self.a = -self.a;
        self.conjugate()
    }
}

impl Neg for &QuadraticSurd {
    type Output = QuadraticSurd;
    fn neg(self) -> QuadraticSurd {
        -self.clone()
    }
}

// Terms with independent radicals have no exact result and panic.
operators! {
    [] QuadraticSurd, [];
    + |a, b| check(a.checked_add(b));
    - |a, b| check(a.checked_sub(b));
    * |a, b| check(a.checked_mul(b));
    / |a, b| check(a.checked_div(b));
}
accumulate!([] QuadraticSurd, []; Rational::ZERO.into(), Rational::ONE.into());

impl QuadraticSurd {
    /// Represent a binary32 value exactly, with zero radical part.
    ///
    /// # Errors
    /// Rejects nonfinite values.
    pub fn from_f32(x: f32) -> Result<Self, ConversionError> {
        Rational::from_f32(x).map(Self::from)
    }

    /// Represent a binary64 value exactly, with zero radical part.
    ///
    /// # Errors
    /// Rejects nonfinite values.
    pub fn from_f64(x: f64) -> Result<Self, ConversionError> {
        Rational::from_f64(x).map(Self::from)
    }

    /// Construct `a + b√d`.
    ///
    /// # Errors
    ///
    /// A negative radicand is outside the real domain.
    pub fn new(a: Rational, b: Rational, d: Rational) -> Result<Self, ConversionError> {
        if d < Rational::ZERO {
            return Err(ConversionError::Invalid);
        }
        match d.sqrt_exact() {
            Ok(r) => Ok(Self::from(a + b * r)),
            Err(ConversionError::Inexact) => Ok(Self::scaled(a, b, &d)),
            Err(e) => Err(e),
        }
    }

    /// Nonnegative square root of a rational.
    ///
    /// # Errors
    ///
    /// Rejects negative values.
    pub fn sqrt(d: Rational) -> Result<Self, ConversionError> {
        Self::new(Rational::ZERO, Rational::ONE, d)
    }

    /// Combine coefficients when the radicand is already known to be a nonsquare.
    fn scaled(a: Rational, b: Rational, d: &Rational) -> Self {
        Self {
            a,
            q: &b * &b * d,
            subtract: b < Rational::ZERO && *d != Rational::ZERO,
        }
    }

    /// The rational part, the magnitude squared of the radical, and whether
    /// to subtract its square root.
    pub const fn parts(&self) -> (&Rational, &Rational, bool) {
        (&self.a, &self.q, self.subtract)
    }

    /// The exact value if this is a rational number.
    pub fn as_rational(&self) -> Option<&Rational> {
        (self.q == Rational::ZERO).then_some(&self.a)
    }

    /// Round to the nearest binary32 value, breaking ties to even.
    /// Only a rational value can be exact.
    pub fn to_f32(&self) -> crate::Conversion<f32> {
        if let Some(r) = self.as_rational() {
            return r.to_f32();
        }

        let (neg, bits) = self.irrational_bits(crate::binary::F32);
        crate::binary::signed32(neg, bits)
    }

    /// Round to the nearest binary64 value, breaking ties to even.
    /// Only a rational value can be exact.
    pub fn to_f64(&self) -> crate::Conversion<f64> {
        if let Some(r) = self.as_rational() {
            return r.to_f64();
        }

        let (neg, bits) = self.irrational_bits(crate::binary::F64);
        crate::binary::signed64(neg, bits)
    }

    /// Scale by d × 2^k to make the rational part and every rounding
    /// midpoint integral. The radical is irrational, so its discarded
    /// fraction is nonzero even after cancellation.
    fn irrational_bits(&self, format: crate::binary::Format) -> (bool, crate::Conversion<u64>) {
        let k = (-format.midpoint_exponent()) as usize;
        let d = self.a.denominator();
        let a = self.a.numerator() << k;
        let square = (self.q.numerator().into_parts().1 * &d * &d) << (2 * k);
        let root = crate::BigInt::from((square / self.q.denominator()).sqrt());
        let floor = if self.subtract {
            a - root - 1u8
        } else {
            a + root
        };
        let (sign, mut n) = floor.into_parts();
        let neg = sign == num_bigint::Sign::Minus;
        if neg {
            // For nonintegral y, floor(-y) = -floor(y) - 1.
            n -= 1u8;
        }
        (
            neg,
            format.big_ratio(n, d, format.midpoint_exponent(), true),
        )
    }

    /// Change the sign of the irrational part.
    pub fn conjugate(mut self) -> Self {
        if self.q != Rational::ZERO {
            self.subtract = !self.subtract;
        }
        self
    }

    /// Product with the conjugate.
    pub fn norm(&self) -> Rational {
        &self.a * &self.a - &self.q
    }

    /// Negate the coefficient if this radical is subtracted.
    fn signed(&self, x: Rational) -> Rational {
        if self.subtract { -x } else { x }
    }

    /// Combine two radical terms in the same quadratic field. Express the
    /// second radical as a rational multiple of the first.
    fn combine(
        &self,
        other: &Self,
        a: Rational,
        b: Rational,
        c: Rational,
    ) -> Result<Self, ConversionError> {
        if self.q == Rational::ZERO || b == Rational::ZERO {
            return Ok(Self::scaled(a, other.signed(c), &other.q));
        }
        let factor = other.q.checked_div(&self.q)?.sqrt_exact()?;
        Ok(Self::scaled(
            a,
            self.signed(b) + other.signed(c) * factor,
            &self.q,
        ))
    }

    /// Add exactly, including radicals that differ by a rational square factor.
    ///
    /// # Errors
    ///
    /// Returns `Inexact` if the sum needs two independent radicals.
    pub fn checked_add(&self, rhs: &Self) -> Result<Self, ConversionError> {
        self.combine(rhs, &self.a + &rhs.a, Rational::ONE, Rational::ONE)
    }

    /// Subtract exactly.
    ///
    /// # Errors
    ///
    /// Returns `Inexact` if the difference needs two independent radicals.
    pub fn checked_sub(&self, rhs: &Self) -> Result<Self, ConversionError> {
        self.combine(rhs, &self.a - &rhs.a, Rational::ONE, -Rational::ONE)
    }

    /// Multiply exactly. Pure radicals may come from different quadratic fields.
    ///
    /// # Errors
    ///
    /// Returns `Inexact` if the product needs more than one radical.
    pub fn checked_mul(&self, rhs: &Self) -> Result<Self, ConversionError> {
        let q = &self.q * &rhs.q;
        let sign = self.subtract != rhs.subtract;
        if self.a == Rational::ZERO && rhs.a == Rational::ZERO {
            let r = Self::sqrt(q)?;
            return Ok(if sign { -r } else { r });
        }
        let cross = q.sqrt_exact()?;
        let a = &self.a * &rhs.a + if sign { -cross } else { cross };
        self.combine(rhs, a, rhs.a.clone(), self.a.clone())
    }

    /// Divide using the conjugate and the rational norm.
    ///
    /// # Errors
    ///
    /// Rejects a zero divisor and quotients outside a single quadratic field.
    pub fn checked_div(&self, rhs: &Self) -> Result<Self, ConversionError> {
        let inv = rhs.norm().checked_recip()?;
        let reciprocal = Self::scaled(&rhs.a * &inv, -rhs.signed(inv), &rhs.q);
        self.checked_mul(&reciprocal)
    }

    /// Enclose the exact value with outward rounding at the requested precision.
    /// Near cancellation, increase precision to narrow the enclosure.
    ///
    /// # Errors
    ///
    /// Fails when a bound cannot be represented in the supplied context.
    #[cfg(feature = "apd")]
    pub fn enclose<C: FloatContext>(
        &self,
        cx: &mut C,
    ) -> Result<Interval<C::Value>, ConversionError> {
        let a = Interval::from_rational(&self.a, cx)?;
        if self.q == Rational::ZERO {
            return Ok(a);
        }
        let r = Interval::from_rational(&self.q, cx)?.sqrt_with(cx)?;
        if self.subtract {
            a.sub_with(&r, cx)
        } else {
            a.add_with(&r, cx)
        }
    }
}
