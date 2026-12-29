//! Exact octonions from a pair of rational quaternions.

use crate::{
    ConversionError, Quaternion, Rational,
    operators::{accumulate, negate, operators},
};

/// An octonion `a + bℓ` with two [`Quaternion`] components.
///
/// The Cayley–Dickson product uses the following convention, where
/// `conj` denotes quaternion conjugation.
///
/// ```text
/// (a, b) (c, d) = (a c − conj(d) b, d a + b conj(c))
/// ```
///
/// Number the imaginary units `I, J, K, L, IL, JL, KL` from 1 through 7.
/// Their squares are −1. The oriented Fano triples are 123, 145, 246,
/// 347, 176, 257 and 365. Each cyclic pair in a triple multiplies to the
/// remaining unit. Reversing the pair negates the result.
///
/// Multiplication is alternative but generally neither commutative nor
/// associative. Parenthesize each product of three or more factors to
/// specify the grouping. There is no iterator product.
///
/// ```
/// use numkit::Octonion as O;
/// assert_eq!((O::I * O::J) * O::L, O::KL);
/// assert_eq!(O::I * (O::J * O::L), -O::KL);
/// let q = O::ONE + O::I + O::JL;
/// let inverse = q.checked_recip()?;
/// assert_eq!(&inverse * (&q * O::K), O::K);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
///
/// The components are exact rationals. Large inputs and repeated
/// operations can exhaust memory.
#[must_use]
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Octonion {
    /// Quaternion in the first summand.
    pub a: Quaternion,
    /// Quaternion multiplying ℓ on its left.
    pub b: Quaternion,
}

impl Octonion {
    /// Additive identity.
    pub const ZERO: Self = Self::new(Quaternion::ZERO, Quaternion::ZERO);
    /// Multiplicative identity.
    pub const ONE: Self = Self::new(Quaternion::ONE, Quaternion::ZERO);
    /// First quaternion unit.
    pub const I: Self = Self::new(Quaternion::I, Quaternion::ZERO);
    /// Second quaternion unit.
    pub const J: Self = Self::new(Quaternion::J, Quaternion::ZERO);
    /// Third quaternion unit.
    pub const K: Self = Self::new(Quaternion::K, Quaternion::ZERO);
    /// Fourth imaginary unit ℓ.
    pub const L: Self = Self::new(Quaternion::ZERO, Quaternion::ONE);
    /// The product `I * L`.
    pub const IL: Self = Self::new(Quaternion::ZERO, Quaternion::I);
    /// The product `J * L`.
    pub const JL: Self = Self::new(Quaternion::ZERO, Quaternion::J);
    /// The product `K * L`.
    pub const KL: Self = Self::new(Quaternion::ZERO, Quaternion::K);

    /// Construct `a + bℓ`.
    pub const fn new(a: Quaternion, b: Quaternion) -> Self {
        Self { a, b }
    }

    /// Negate the seven imaginary components. Conjugation reverses products.
    pub fn conj(&self) -> Self {
        Self::new(self.a.conj(), -&self.b)
    }

    /// The sum of the squares of all eight rational components.
    pub fn norm_sqr(&self) -> Rational {
        self.a.norm_sqr() + self.b.norm_sqr()
    }

    /// The two-sided inverse, obtained by dividing the conjugate by
    /// the squared norm. For nonzero `x` the inverse cancels on either
    /// side, as in `x⁻¹ (x y) = y` and `(y x) x⁻¹ = y`.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::DivisionByZero`] for the zero octonion.
    pub fn checked_recip(&self) -> Result<Self, ConversionError> {
        let scale = Quaternion::from(self.norm_sqr().checked_recip()?);
        Ok(Self::new(self.a.conj() * &scale, -(&self.b * scale)))
    }
}

impl From<Quaternion> for Octonion {
    fn from(a: Quaternion) -> Self {
        Self::new(a, Quaternion::ZERO)
    }
}

impl From<Rational> for Octonion {
    fn from(re: Rational) -> Self {
        Self::from(Quaternion::from(re))
    }
}

operators! {
    [] Octonion, [];
    + |x, y| Octonion::new(&x.a + &y.a, &x.b + &y.b);
    - |x, y| Octonion::new(&x.a - &y.a, &x.b - &y.b);
    * |x, y| Octonion::new(
        (&x.a * &y.a) - (y.b.conj() * &x.b),
        (&y.b * &x.a) + (&x.b * y.a.conj()),
    );
}
negate!([] Octonion, []; |x| Octonion::new(-&x.a, -&x.b));
// Addition is associative. Products require the caller's choice of grouping.
accumulate!(@impl Sum sum Add add [] Octonion, [], Octonion::ZERO);
