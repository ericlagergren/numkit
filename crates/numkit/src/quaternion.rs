//! Hamilton's quaternions over the rational numbers.

use crate::{
    ConversionError, Rational,
    operators::{accumulate, negate, operators},
};

/// A quaternion `re + i·𝐢 + j·𝐣 + k·𝐤` with exact rational components.
///
/// Multiplication is associative and generally depends on operand order.
/// The imaginary units square to −1, with `I * J = K`, `J * K = I` and
/// `K * I = J`. Reversing any of these three products negates it.
/// Iterator products preserve the order of the factors.
///
/// ```
/// use numkit::Quaternion as H;
/// assert_eq!(H::I * H::J, H::K);
/// assert_eq!(H::J * H::I, -H::K);
///
/// // A quarter turn about the k axis maps i to j.
/// let q = H::ONE + H::K;
/// assert_eq!(&q * H::I * q.checked_recip()?, H::J);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
///
/// Storage grows with the size of the rational components. Limit input
/// sizes and repeated products when working with untrusted data.
#[must_use]
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Quaternion {
    /// Real component.
    pub re: Rational,
    /// Coefficient of the first imaginary unit.
    pub i: Rational,
    /// Coefficient of the second imaginary unit.
    pub j: Rational,
    /// Coefficient of the third imaginary unit.
    pub k: Rational,
}

impl Quaternion {
    /// Additive identity.
    pub const ZERO: Self = Self::new(
        Rational::ZERO,
        Rational::ZERO,
        Rational::ZERO,
        Rational::ZERO,
    );
    /// Multiplicative identity.
    pub const ONE: Self = Self::new(
        Rational::ONE,
        Rational::ZERO,
        Rational::ZERO,
        Rational::ZERO,
    );
    /// First imaginary unit.
    pub const I: Self = Self::new(
        Rational::ZERO,
        Rational::ONE,
        Rational::ZERO,
        Rational::ZERO,
    );
    /// Second imaginary unit.
    pub const J: Self = Self::new(
        Rational::ZERO,
        Rational::ZERO,
        Rational::ONE,
        Rational::ZERO,
    );
    /// Third imaginary unit.
    pub const K: Self = Self::new(
        Rational::ZERO,
        Rational::ZERO,
        Rational::ZERO,
        Rational::ONE,
    );

    /// Construct from the real component followed by the three imaginary components.
    pub const fn new(re: Rational, i: Rational, j: Rational, k: Rational) -> Self {
        Self { re, i, j, k }
    }

    /// Conjugate by negating the three imaginary components.
    /// Conjugation reverses products, so `(a * b).conj() == b.conj() * a.conj()`.
    pub fn conj(&self) -> Self {
        Self::new(self.re.clone(), -&self.i, -&self.j, -&self.k)
    }

    /// Squared norm, the real component of the product with the conjugate.
    pub fn norm_sqr(&self) -> Rational {
        &self.re * &self.re + &self.i * &self.i + &self.j * &self.j + &self.k * &self.k
    }

    /// Return the two-sided inverse, the conjugate divided by the squared norm.
    /// For nonzero `b`, solve `x * b = a` by multiplying `a` on the right by
    /// the inverse. Solve `b * x = a` by multiplying on the left.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::DivisionByZero`] for the zero quaternion.
    pub fn checked_recip(&self) -> Result<Self, ConversionError> {
        let scale = self.norm_sqr().checked_recip()?;
        let re = &self.re * &scale;
        let scale = -scale;
        Ok(Self::new(
            re,
            &self.i * &scale,
            &self.j * &scale,
            &self.k * &scale,
        ))
    }
}

impl From<Rational> for Quaternion {
    fn from(re: Rational) -> Self {
        Self::new(re, Rational::ZERO, Rational::ZERO, Rational::ZERO)
    }
}

operators! {
    [] Quaternion, [];
    + |a, b| Quaternion::new(&a.re + &b.re, &a.i + &b.i, &a.j + &b.j, &a.k + &b.k);
    - |a, b| Quaternion::new(&a.re - &b.re, &a.i - &b.i, &a.j - &b.j, &a.k - &b.k);
    * |a, b| Quaternion::new(
        &a.re * &b.re - &a.i * &b.i - &a.j * &b.j - &a.k * &b.k,
        &a.re * &b.i + &a.i * &b.re + &a.j * &b.k - &a.k * &b.j,
        &a.re * &b.j + &a.j * &b.re + &a.k * &b.i - &a.i * &b.k,
        &a.re * &b.k + &a.k * &b.re + &a.i * &b.j - &a.j * &b.i,
    );
}
negate!([] Quaternion, []; |q| Quaternion::new(-&q.re, -&q.i, -&q.j, -&q.k));
accumulate!([] Quaternion, []; Quaternion::ZERO, Quaternion::ONE);
