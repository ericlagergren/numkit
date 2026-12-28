//! Dense exact polynomials over the rationals.

mod basis;
mod minimax;
mod product;
mod series;
#[cfg_attr(has_allocator_api, clippy::msrv = "1.100.0")]
mod sturm;
mod subresultant;

use alloc::vec::Vec;
use core::iter::{once, repeat_n};

use num_integer::Integer;
pub use sturm::{AlgebraicReal, DiskRootCount, RealRootCount, RealRootCounter};

use super::{Polynomial, PolynomialCoefficient};
#[cfg(has_allocator_api)]
use crate::allocator::{Allocator, Global};
use crate::{
    BigInt, BigUint, ConversionError, DecimalOperand, Rational,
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
/// Dense products can use packed integer multiplication. Division and
/// remainder use polynomial long division. The `/` and `%` operators panic
/// for a zero divisor. Use [`Self::checked_div_rem`] to handle this case.
/// For a cap on coefficient growth, see [`Self::checked_mul_with_max_bits`]
/// and [`Self::checked_div_rem_with_max_bits`]. Limit the degree separately
/// when working with untrusted inputs.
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
#[derive(Clone)]
#[must_use]
pub struct RationalPolynomial<#[cfg(has_allocator_api)] A: Allocator = Global> {
    /// Empty or starting with a nonzero leading coefficient.
    #[cfg(not(has_allocator_api))]
    coefficients: Vec<Rational>,
    /// Normalized coefficients in the selected allocator.
    #[cfg(has_allocator_api)]
    coefficients: Vec<Rational, A>,
}

impl Default for RationalPolynomial {
    fn default() -> Self {
        Self::ZERO
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator> core::fmt::Debug
    for allocated!(A, RationalPolynomial)
{
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("RationalPolynomial")
            .field("coefficients", &self.coefficients)
            .finish()
    }
}
impl<#[cfg(has_allocator_api)] A: Allocator, #[cfg(has_allocator_api)] B: Allocator>
    PartialEq<allocated!(B, RationalPolynomial)> for allocated!(A, RationalPolynomial)
{
    fn eq(&self, other: &allocated!(B, RationalPolynomial)) -> bool {
        self.coefficients == other.coefficients
    }
}
impl<#[cfg(has_allocator_api)] A: Allocator> Eq for allocated!(A, RationalPolynomial) {}
impl<#[cfg(has_allocator_api)] A: Allocator> core::hash::Hash
    for allocated!(A, RationalPolynomial)
{
    fn hash<H: core::hash::Hasher>(&self, state: &mut H) {
        self.coefficients.hash(state);
    }
}

/// The leading coefficient and monic square-free factors of a nonzero
/// polynomial. See [`RationalPolynomial::square_free_factorization`].
#[derive(Debug, Clone, PartialEq, Eq)]
#[must_use]
pub struct SquareFreeFactorization {
    /// The scalar multiplying the product of the factor powers.
    pub unit: Rational,
    /// Pairs of (factor, multiplicity), in increasing order of multiplicity.
    pub factors: Vec<(RationalPolynomial, usize)>,
}

/// Least common denominator. Stop early if it already exceeds the
/// packing budget. Callers needing the exact value pass u64::MAX.
fn common_denominator(a: &[Rational], max_bits: u64) -> BigUint {
    let mut d = BigUint::ONE;
    for x in a {
        if !x.denominator_limbs().eq([1]) {
            d = d.lcm(&x.denominator());
            if d.bits() > max_bits {
                break;
            }
        }
    }
    d
}

/// Scale just once per input coefficient before integer arithmetic.
fn clear_denominators(a: &[Rational], d: &BigUint) -> Vec<BigInt> {
    if *d == BigUint::ONE {
        return a.iter().map(Rational::numerator).collect();
    }
    a.iter()
        .map(|x| x.numerator() * BigInt::from(d / x.denominator()))
        .collect()
}

impl RationalPolynomial {
    /// The zero polynomial, with no degree.
    pub const ZERO: Self = Self {
        coefficients: Vec::new(),
    };

    /// Take descending coefficients, stripping any leading zeros.
    pub fn new(coefficients: impl Into<Vec<Rational>>) -> Self {
        Self::normalize(coefficients.into())
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, RationalPolynomial) {
    /// Collect descending coefficients in the given allocator. Nested
    /// arbitrary-precision integers retain their own allocation policy.
    #[cfg(has_allocator_api)]
    pub fn new_in(coefficients: impl IntoIterator<Item = Rational>, allocator: A) -> Self {
        let it = coefficients.into_iter();
        let mut out = vec_in!(it.size_hint().0, allocator);
        out.extend(it);
        Self::normalize(out)
    }

    /// Allocator used by the coefficient vector.
    #[cfg(has_allocator_api)]
    pub fn allocator(&self) -> &A {
        self.coefficients.allocator()
    }

    /// Return zero in the same allocator.
    fn zero_like(&self) -> Self {
        Self {
            coefficients: vec_in!(0, self.allocator().clone()),
        }
    }

    /// Collect coefficients in the receiver's allocator and trim leading zeros.
    fn collect_like(&self, terms: impl Iterator<Item = Rational>) -> Self {
        let mut coefficients = vec_in!(terms.size_hint().0, self.allocator().clone());
        coefficients.extend(terms);
        Self::normalize(coefficients)
    }

    /// Strip leading zeros in place.
    fn normalize(mut coefficients: allocated!(A, Vec, Rational)) -> Self {
        let leading = coefficients
            .iter()
            .take_while(|x| x.is_zero_coefficient())
            .count();
        coefficients.rotate_left(leading);
        coefficients.truncate(coefficients.len() - leading);
        Self { coefficients }
    }

    /// Borrow the normalized coefficients, highest degree first.
    pub const fn coefficients(&self) -> &[Rational] {
        self.coefficients.as_slice()
    }

    /// Return the normalized coefficients without cloning.
    pub fn into_coefficients(self) -> allocated!(A, Vec, Rational) {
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
        self.collect_like(
            self.coefficients
                .iter()
                .zip(powers)
                .map(|(a, k)| a * Rational::from_integer(k as i128)),
        )
    }

    /// Formal antiderivative with the specified value at zero.
    pub fn integral(&self, constant: Rational) -> Self {
        let powers = (1..=self.coefficients.len()).rev();
        self.collect_like(
            self.coefficients
                .iter()
                .zip(powers)
                .map(|(a, k)| a / Rational::from_integer(k as i128))
                .chain(once(constant)),
        )
    }

    /// Align constant terms by padding the shorter polynomial on the left.
    fn combine(&self, rhs: &Self, subtract: bool) -> Self {
        let a = self.coefficients();
        let b = rhs.coefficients();
        let n = a.len().max(b.len());
        let zero = Rational::ZERO;
        let left = repeat_n(&zero, n - a.len()).chain(a);
        let right = repeat_n(&zero, n - b.len()).chain(b);
        self.collect_like(
            left.zip(right)
                .map(|(x, y)| if subtract { x - y } else { x + y }),
        )
    }

    /// Polynomial quotient, discarding the remainder.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::DivisionByZero`] for the zero polynomial.
    pub fn checked_div(&self, divisor: &Self) -> Result<Self, ConversionError> {
        self.checked_div_rem(divisor).map(|(q, _)| q)
    }

    /// Polynomial remainder, discarding the quotient.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::DivisionByZero`] for the zero polynomial.
    pub fn checked_rem(&self, divisor: &Self) -> Result<Self, ConversionError> {
        self.checked_div_rem(divisor).map(|(_, r)| r)
    }

    /// Exact quotient and remainder satisfying `self = divisor * q + r`.
    /// The remainder is zero or has degree less than that of `divisor`.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::DivisionByZero`] for the zero polynomial.
    pub fn checked_div_rem(&self, divisor: &Self) -> Result<(Self, Self), ConversionError> {
        self.divide(divisor, None)
    }

    /// Long division with a bit limit on the absolute numerator and
    /// denominator of each input, quotient and running remainder coefficient.
    /// The limit applies after reduction, including before later cancellations.
    /// Individual arithmetic operations may need more temporary space.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::DivisionByZero`] for a zero divisor,
    /// [`ConversionError::Invalid`] for a zero limit and
    /// [`ConversionError::Range`] if a component exceeds the limit.
    pub fn checked_div_rem_with_max_bits(
        &self,
        divisor: &Self,
        limit: u64,
    ) -> Result<(Self, Self), ConversionError> {
        self.divide(divisor, Some(limit))
    }

    /// Reject oversized inputs before allocating the output.
    fn check_inputs(&self, rhs: &Self, limit: u64) -> Result<(), ConversionError> {
        if limit == 0 {
            return Err(ConversionError::Invalid);
        }
        for x in self.coefficients.iter().chain(rhs.coefficients()) {
            x.check_bits(limit)?;
        }
        Ok(())
    }

    /// Replace each canceled term with its quotient coefficient.
    /// The suffix of length deg(divisor) holds the remainder.
    fn divide(&self, divisor: &Self, limit: Option<u64>) -> Result<(Self, Self), ConversionError> {
        let (lead, tail) = divisor
            .coefficients
            .split_first()
            .ok_or(ConversionError::DivisionByZero)?;
        if let Some(bits) = limit {
            self.check_inputs(divisor, bits)?;
        }
        let n = self.coefficients.len().saturating_sub(tail.len());
        if n == 0 {
            return Ok((self.zero_like(), self.clone()));
        }
        let mut coefficients = self.coefficients.clone();
        let mut rest = coefficients.as_mut_slice();
        while let [head, next @ ..] = rest {
            if next.len() < tail.len() {
                break;
            }
            if !head.is_zero_coefficient() {
                *head /= lead;
                if let Some(bits) = limit {
                    head.check_bits(bits)?;
                }
                for (slot, b) in next.iter_mut().zip(tail) {
                    if b.is_zero_coefficient() {
                        continue;
                    }
                    *slot -= &*head * b;
                    if let Some(bits) = limit {
                        slot.check_bits(bits)?;
                    }
                }
            }
            rest = next;
        }
        let remainder = coefficients.split_off(n);
        Ok((Self { coefficients }, Self::normalize(remainder)))
    }
}
impl RationalPolynomial {
    /// Divide a nonzero polynomial by its leading coefficient. Leave zero alone.
    fn monic(mut self) -> Self {
        if let Some((lead, tail)) = self.coefficients.split_first_mut()
            && *lead != Rational::ONE
        {
            for c in tail {
                *c /= &*lead;
            }
            *lead = Rational::ONE;
        }
        self
    }

    /// Group the monic factors of equal multiplicity. Each returned factor
    /// is square-free and coprime to every other factor. Multiplying their
    /// powers by the unit reconstructs the input. A nonzero constant gives
    /// an empty factor list. Zero has no such factorization and gives `None`.
    ///
    /// ```
    /// use numkit::{Rational as R, RationalPolynomial as P};
    ///
    /// let a = P::new([R::ONE, -R::ONE]);
    /// let b = P::new([R::ONE, R::ONE]);
    /// let p = -&a * &b * &b;
    /// let decomposition = p.square_free_factorization().unwrap();
    /// assert_eq!(decomposition.unit, -R::ONE);
    /// assert_eq!(decomposition.factors, [(a, 1), (b, 2)]);
    /// ```
    pub fn square_free_factorization(&self) -> Option<SquareFreeFactorization> {
        let unit = self.coefficients.first()?.clone();
        let mut factors = Vec::new();
        let f = self.clone().monic();
        let mut repeated = f.gcd(&f.derivative());
        let mut layer = &f / &repeated;
        let mut multiplicity = 1;
        // The layer contains each factor of multiplicity >= i once.
        // Intersect it with the remaining powers to get layer i+1.
        while layer.degree() > Some(0) {
            let next = layer.gcd(&repeated);
            let factor = &layer / &next;
            if factor.degree() > Some(0) {
                factors.push((factor, multiplicity));
            }
            repeated /= &next;
            layer = next;
            multiplicity += 1;
        }
        Some(SquareFreeFactorization { unit, factors })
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
    [#[cfg(has_allocator_api)] A:Allocator+Clone] allocated!(A,RationalPolynomial), [];
    + |a, b| a.combine(b, false);
    - |a, b| a.combine(b, true);
    * |a, b| a.product(b);
    / |a, b| check(a.checked_div(b));
    % |a, b| check(a.checked_rem(b));
}

negate!([#[cfg(has_allocator_api)] A:Allocator+Clone] allocated!(A,RationalPolynomial), []; |a| a.collect_like(a.coefficients.iter().map(|c| -c)));
