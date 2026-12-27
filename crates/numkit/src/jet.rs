//! Truncated univariate Taylor series over the same scalars as dual numbers.

use core::{
    array,
    ops::{Add, Div, Mul, Neg, Sub},
};

use crate::{ConversionError, DecimalArithmetic, DecimalExp, DecimalTrig, PairScalar};

/// The first `N` coefficients of a Taylor series in a formal increment `h`.
/// Coefficient `k` is the derivative of order `k` divided by `k!`.
/// Products discard terms of degree `N` and above. There is no remainder
/// bound. `N = 0` stores no coefficients, even for a constant.
///
/// A jet uses inline storage. Scalar arithmetic retains its usual rounding
/// and resource limits. Use rational coefficients for exact polynomial work.
///
/// ```
/// use numkit::{Bid64, Jet};
/// let x = Jet::<Bid64, 4>::variable(Bid64::try_from(2).unwrap());
/// let cube = x * x * x;
/// assert_eq!(cube.into_coefficients(), [8, 12, 6, 1].map(|n| Bid64::try_from(n).unwrap()));
/// assert_eq!(cube.derivative(2), Some(Bid64::try_from(12).unwrap()));
/// assert_eq!(cube.derivative(4), None);
/// ```
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
#[must_use]
pub struct Jet<T, const N: usize> {
    /// Ascending powers of the increment.
    coeffs: [T; N],
}

impl<T, const N: usize> Jet<T, N> {
    /// Construct from the constant term through the highest retained order.
    pub const fn from_coefficients(coeffs: [T; N]) -> Self {
        Self { coeffs }
    }

    /// Borrow the factorial-scaled coefficients in ascending order.
    pub const fn coefficients(&self) -> &[T; N] {
        &self.coeffs
    }

    /// Recover the coefficients in ascending order.
    pub fn into_coefficients(self) -> [T; N] {
        self.coeffs
    }
}

impl<T: PairScalar, const N: usize> Jet<T, N> {
    /// Seed a constant series.
    pub fn constant(value: T) -> Self {
        let mut coeffs = [const { T::PAIR_ZERO }; N];
        if let Some(c) = coeffs.first_mut() {
            *c = value;
        }
        Self { coeffs }
    }

    /// Seed the series `value + h`.
    pub fn variable(value: T) -> Self {
        let mut jet = Self::constant(value);
        if let Some(c) = jet.coeffs.get_mut(1) {
            *c = T::PAIR_ONE;
        }
        jet
    }

    /// Recover a derivative by multiplying its coefficient by the factorial.
    /// Returns `None` outside the stored orders. The scalar may overflow
    /// even if the scaled coefficient itself fits.
    pub fn derivative(&self, order: usize) -> Option<T> {
        let mut value = self.coeffs.get(order)?.clone();
        let mut factor = T::PAIR_ONE;
        for _ in 1..order {
            factor = factor + T::PAIR_ONE;
            value = value * factor.clone();
        }
        Some(value)
    }

    /// Substitute an increment series into this jet using truncated Horner steps.
    /// For `f` expanded at `g(a)`, the argument must be `g(a + h) - g(a)`.
    ///
    /// # Errors
    ///
    /// A nonzero inner constant gives [`ConversionError::Invalid`]. In that
    /// case omitted high powers could affect the retained coefficients.
    pub fn try_compose(&self, increment: &Self) -> Result<Self, ConversionError> {
        if increment.coeffs.first().is_some_and(|c| *c != T::PAIR_ZERO) {
            return Err(ConversionError::Invalid);
        }
        let mut terms = self.coeffs.iter().rev();
        let Some(last) = terms.next() else {
            return Ok(self.clone());
        };
        let mut result = Self::constant(last.clone());
        for c in terms {
            result = &result * increment;
            if let Some(value) = result.coeffs.first_mut() {
                *value = c.clone();
            }
        }
        Ok(result)
    }

    /// Solve for the quotient coefficients in ascending order.
    ///
    /// # Errors
    ///
    /// A zero denominator at the expansion point gives
    /// [`ConversionError::DivisionByZero`]. An empty denominator has
    /// no constant term and gives [`ConversionError::Invalid`].
    pub fn try_div(&self, denominator: &Self) -> Result<Self, ConversionError>
    where
        T: Div<Output = T>,
    {
        let Some((d, tail)) = denominator.coeffs.split_first() else {
            return Err(ConversionError::Invalid);
        };
        if *d == T::PAIR_ZERO {
            return Err(ConversionError::DivisionByZero);
        }
        let mut q = Self::constant(T::PAIR_ZERO);
        for (n, c) in self.coeffs.iter().enumerate() {
            let (known, next) = q.coeffs.split_at_mut(n);
            let mut rem = c.clone();
            for (a, b) in tail.iter().zip(known.iter().rev()) {
                rem = rem - a.clone() * b.clone();
            }
            if let Some(value) = next.first_mut() {
                *value = rem / d.clone();
            }
        }
        Ok(q)
    }
}

impl<T: PairScalar, const N: usize> Add for Jet<T, N> {
    type Output = Self;
    fn add(mut self, rhs: Self) -> Self {
        for (x, y) in self.coeffs.iter_mut().zip(rhs.coeffs) {
            *x = core::mem::replace(x, T::PAIR_ZERO) + y;
        }
        self
    }
}

impl<T: PairScalar, const N: usize> Sub for Jet<T, N> {
    type Output = Self;
    fn sub(mut self, rhs: Self) -> Self {
        for (x, y) in self.coeffs.iter_mut().zip(rhs.coeffs) {
            *x = core::mem::replace(x, T::PAIR_ZERO) - y;
        }
        self
    }
}

impl<T: Neg<Output = T>, const N: usize> Neg for Jet<T, N> {
    type Output = Self;
    fn neg(self) -> Self {
        Self::from_coefficients(self.coeffs.map(Neg::neg))
    }
}

impl<T: PairScalar, const N: usize> Mul for &Jet<T, N> {
    type Output = Jet<T, N>;
    fn mul(self, rhs: Self) -> Self::Output {
        Jet::from_coefficients(array::from_fn(|k| {
            let a = self.coeffs.split_at(k + 1).0;
            let b = rhs.coeffs.split_at(k + 1).0;
            if let ([x, dx], [y, dy]) = (a, b) {
                // Match Dual's fused product rule at the first derivative.
                return T::sum_products(x, dy, dx, y);
            }
            a.iter()
                .zip(b.iter().rev())
                .map(|(x, y)| x.clone() * y.clone())
                .reduce(Add::add)
                .unwrap_or(T::PAIR_ZERO)
        }))
    }
}

impl<T: PairScalar, const N: usize> Mul for Jet<T, N> {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        &self * &rhs
    }
}

impl<T: PairScalar + DecimalArithmetic, const N: usize> Jet<T, N> {
    /// Given y' = x' z, integrate coefficient n−1 of the product using
    /// the known prefix of z. The caller supplies exactly n known terms.
    fn integrate_product(&self, z: &[T]) -> Result<T, ConversionError> {
        let mut k = T::PAIR_ZERO;
        let mut sum = T::PAIR_ZERO;
        for (a, b) in self.coeffs.iter().skip(1).zip(z.iter().rev()) {
            k = k.try_add(&T::PAIR_ONE)?;
            sum = sum.try_add(&a.try_mul(&k)?.try_mul(b)?)?;
        }
        sum.try_div(&k)
    }

    /// Natural exponential using the recurrence `y' = x' y`.
    ///
    /// # Errors
    ///
    /// Propagates scalar exponential and arithmetic errors.
    pub fn try_exp(&self) -> Result<Self, ConversionError>
    where
        T: DecimalExp,
    {
        let Some(x) = self.coeffs.first() else {
            return Ok(self.clone());
        };
        let mut y = Self::constant(x.try_exp()?);
        for n in 1..N {
            let (known, next) = y.coeffs.split_at_mut(n);
            if let Some(value) = next.first_mut() {
                *value = self.integrate_product(known)?;
            }
        }
        Ok(y)
    }

    /// Sine and cosine in radians using the coupled derivative recurrences.
    ///
    /// # Errors
    ///
    /// Propagates scalar trigonometric and arithmetic errors.
    pub fn try_sin_cos(&self) -> Result<(Self, Self), ConversionError>
    where
        T: DecimalTrig,
    {
        let Some(x) = self.coeffs.first() else {
            return Ok((self.clone(), self.clone()));
        };
        let (sin, cos) = x.try_sin_cos()?;
        let (mut s, mut c) = (Self::constant(sin), Self::constant(cos));
        for n in 1..N {
            let (sk, sn) = s.coeffs.split_at_mut(n);
            let (ck, cn) = c.coeffs.split_at_mut(n);
            if let (Some(a), Some(b)) = (sn.first_mut(), cn.first_mut()) {
                *a = self.integrate_product(ck)?;
                *b = self.integrate_product(sk)?.try_neg()?;
            }
        }
        Ok((s, c))
    }
}
