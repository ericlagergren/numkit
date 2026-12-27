//! Dense exact polynomials over the rationals.

use alloc::{vec, vec::Vec};
use core::iter::{once, repeat_n};

use super::{Polynomial, PolynomialCoefficient};
use crate::{
    ConversionError, DecimalOperand, Rational,
    operators::{check, negate, operators},
    traits::polynomial::rational_horner,
};

impl PolynomialCoefficient for Rational {
    fn is_zero_coefficient(&self) -> bool {
        *self == Self::ZERO
    }
}

/// An owned polynomial with exact [`Rational`] coefficients in descending
/// order. Leading zeros are removed. The empty vector represents zero.
///
/// Arithmetic, differentiation, integration and Horner evaluation are exact.
/// Multiplication uses schoolbook convolution. Division and remainder use
/// polynomial long division. The `/` and `%` operators panic for a zero
/// divisor. Use [`Self::checked_div_rem`] to handle this case explicitly.
/// Exact coefficients can grow in both numerator and denominator. Limit
/// the degree and coefficient sizes when working with untrusted inputs.
///
/// ```
/// use numkit::{Rational as R, RationalPolynomial as P};
///
/// let a = P::new([R::ONE, R::ZERO, -R::ONE]); // x² − 1
/// let b = P::new([R::ONE, -R::ONE]);          // x − 1
/// let (q, r) = a.checked_div_rem(&b)?;
/// assert_eq!(q.coefficients(), &[R::ONE, R::ONE]);
/// assert!(r.is_zero());
/// assert_eq!(a.evaluate(&R::new(1, 2)?), R::new(-3, 4)?);
/// assert_eq!(&b * &q + r, a);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Debug, Clone, Default, PartialEq, Eq, Hash)]
#[must_use]
pub struct RationalPolynomial {
    /// Empty or starting with a nonzero leading coefficient.
    coefficients: Vec<Rational>,
}

impl RationalPolynomial {
    /// The zero polynomial, with no degree.
    pub const ZERO: Self = Self {
        coefficients: Vec::new(),
    };

    /// Take descending coefficients, stripping any leading zeros.
    pub fn new(coefficients: impl Into<Vec<Rational>>) -> Self {
        let mut coefficients = coefficients.into();
        let leading = coefficients
            .iter()
            .take_while(|x| x.is_zero_coefficient())
            .count();
        coefficients.drain(..leading);
        Self { coefficients }
    }

    /// Borrow the normalized coefficients, highest degree first.
    pub const fn coefficients(&self) -> &[Rational] {
        self.coefficients.as_slice()
    }

    /// Return the normalized coefficients without cloning.
    pub fn into_coefficients(self) -> Vec<Rational> {
        self.coefficients
    }

    /// View the normalized coefficients without allocating.
    pub const fn as_polynomial(&self) -> Polynomial<'_, Rational> {
        Polynomial::new(self.coefficients())
    }

    /// Highest power with a nonzero coefficient, or `None` for zero.
    pub const fn degree(&self) -> Option<usize> {
        self.coefficients.len().checked_sub(1)
    }

    /// Whether every coefficient is zero.
    pub const fn is_zero(&self) -> bool {
        self.coefficients.is_empty()
    }

    /// Exact Horner evaluation.
    pub fn evaluate(&self, x: &Rational) -> Rational {
        rational_horner::<false>(x, self.coefficients()).0
    }

    /// Exact value and first derivative in one Horner pass.
    pub fn evaluate_with_derivative(&self, x: &Rational) -> (Rational, Rational) {
        rational_horner::<true>(x, self.coefficients())
    }

    /// Formal derivative. Constants differentiate to zero.
    pub fn derivative(&self) -> Self {
        let powers = (1..self.coefficients.len()).rev();
        let coefficients = self
            .coefficients
            .iter()
            .zip(powers)
            .map(|(a, k)| a * Rational::from_integer(k as i128))
            .collect();
        Self { coefficients }
    }

    /// Formal antiderivative with the specified value at zero.
    pub fn integral(&self, constant: Rational) -> Self {
        let powers = (1..=self.coefficients.len()).rev();
        let coefficients = self
            .coefficients
            .iter()
            .zip(powers)
            .map(|(a, k)| a / Rational::from_integer(k as i128))
            .chain(once(constant))
            .collect::<Vec<_>>();
        Self::new(coefficients)
    }

    /// Align constant terms by padding the shorter polynomial on the left.
    fn combine(&self, rhs: &Self, subtract: bool) -> Self {
        let a = self.coefficients();
        let b = rhs.coefficients();
        let n = a.len().max(b.len());
        let zero = Rational::ZERO;
        let left = repeat_n(&zero, n - a.len()).chain(a);
        let right = repeat_n(&zero, n - b.len()).chain(b);
        Self::new(
            left.zip(right)
                .map(|(x, y)| if subtract { x - y } else { x + y })
                .collect::<Vec<_>>(),
        )
    }

    /// Terms at offsets i and j from the leading terms contribute at i+j.
    fn product(&self, rhs: &Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::ZERO;
        }
        let mut coefficients =
            vec![Rational::ZERO; self.coefficients.len() + rhs.coefficients.len() - 1];
        for (i, a) in self.coefficients.iter().enumerate() {
            if !a.is_zero_coefficient() {
                for (slot, b) in coefficients.iter_mut().skip(i).zip(rhs.coefficients()) {
                    *slot += a * b;
                }
            }
        }
        // The product of nonzero leading terms is nonzero over the rationals.
        Self { coefficients }
    }

    /// Exact quotient and remainder satisfying `self = divisor * q + r`.
    /// The remainder is zero or has degree less than that of `divisor`.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::DivisionByZero`] for the zero polynomial.
    pub fn checked_div_rem(&self, divisor: &Self) -> Result<(Self, Self), ConversionError> {
        let (lead, tail) = divisor
            .coefficients
            .split_first()
            .ok_or(ConversionError::DivisionByZero)?;
        Ok(self.clone().divide(lead, tail))
    }

    /// Divide by a polynomial with nonzero leading coefficient. Each step
    /// replaces one canceled term with its quotient coefficient. The final
    /// suffix, whose length is the divisor degree, contains the remainder.
    fn divide(mut self, lead: &Rational, tail: &[Rational]) -> (Self, Self) {
        let n = self.coefficients.len().saturating_sub(tail.len());
        if n == 0 {
            return (Self::ZERO, self);
        }
        let mut rest = self.coefficients.as_mut_slice();
        while let [head, next @ ..] = rest {
            if next.len() < tail.len() {
                break;
            }
            if !head.is_zero_coefficient() {
                *head /= lead;
                for (slot, b) in next.iter_mut().zip(tail) {
                    *slot -= &*head * b;
                }
            }
            rest = next;
        }
        let remainder = self.coefficients.split_off(n);
        (self, Self::new(remainder))
    }

    /// Monic greatest common divisor. The gcd of two zeros is zero.
    pub fn gcd(&self, rhs: &Self) -> Self {
        let (mut a, mut b) = (self.clone(), rhs.clone());
        while let Some((lead, tail)) = b.coefficients.split_first() {
            let (_, remainder) = a.divide(lead, tail);
            a = b;
            b = remainder;
        }
        if let Some((lead, tail)) = a.coefficients.split_first_mut() {
            for c in tail {
                *c /= &*lead;
            }
            *lead = Rational::ONE;
        }
        a
    }
}

impl From<Polynomial<'_, Rational>> for RationalPolynomial {
    fn from(view: Polynomial<'_, Rational>) -> Self {
        Self::new(view.coefficients())
    }
}

/// Convert each decimal coefficient to its exact rational value, discarding
/// quantum and zero signs. [`crate::Decimal::to_rational`] rejects nonfinite
/// values and expansions outside the decimal limits.
impl<T: DecimalOperand> TryFrom<Polynomial<'_, T>> for RationalPolynomial {
    type Error = ConversionError;

    fn try_from(view: Polynomial<'_, T>) -> Result<Self, Self::Error> {
        let coefficients = view
            .coefficients()
            .iter()
            .map(|a| a.as_decimal().to_rational())
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self::new(coefficients))
    }
}

operators! {
    [] RationalPolynomial, [];
    + |a, b| a.combine(b, false);
    - |a, b| a.combine(b, true);
    * |a, b| a.product(b);
    / |a, b| check(a.checked_div_rem(b)).0;
    % |a, b| check(a.checked_div_rem(b)).1;
}

negate!([] RationalPolynomial, []; |a| RationalPolynomial {
    coefficients: a.coefficients.iter().map(|c| -c).collect(),
});
