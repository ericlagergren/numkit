//! First-order forward differentiation with a fixed number of seed directions.

use core::{array, ops::Div};

use super::{Dual, PairScalar, quotient_slope};
#[cfg(feature = "alloc")]
use crate::Rational;
use crate::{
    ConversionError, DecimalArithmetic, DecimalExp, DecimalFloat, DecimalRoots, DecimalTrig,
    operators::{accumulate, negate, operators},
};

/// A value and `N` first directional derivatives evaluated together.
///
/// [`Self::variables`] seeds the coordinate directions in input order.
/// The `gradient` of a scalar output then contains its partial derivatives.
/// For a vector output, stack the gradients as rows of the Jacobian.
///
/// ```
/// use numkit::{DualN, d64, dec};
/// let [x, y] = DualN::variables([dec!(2 as d64), dec!(3 as d64)]);
/// let f = x * x + y;
/// let g = x * y;
/// assert_eq!(f.value, dec!(7 as d64));
/// assert_eq!([f.gradient, g.gradient], [
///     [dec!(4 as d64), d64::ONE],
///     [dec!(3 as d64), dec!(2 as d64)],
/// ]);
/// ```
///
/// With arbitrary seeds from [`Self::new`], each output row is the
/// corresponding row of the Jacobian times the input seed matrix.
/// `N = 0` carries only the value. `N = 1` converts to and from [`Dual`].
/// The array itself needs no allocation. A scalar can still allocate.
///
/// Operators use [`PairScalar`] arithmetic with the same staged rounding
/// as [`Dual`]. Floating-point exceptional results propagate independently
/// in each direction. Use the checked arithmetic methods to require finite
/// inputs and outputs. For rational scalars, division by zero panics with
/// `/` and returns an error with `checked_div`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct DualN<T, const N: usize> {
    /// Function value.
    pub value: T,
    /// One derivative per seed direction.
    pub gradient: [T; N],
}

impl<T, const N: usize> DualN<T, N> {
    /// Construct a value with an arbitrary row of seed derivatives.
    pub const fn new(value: T, gradient: [T; N]) -> Self {
        Self { value, gradient }
    }
}

impl<T> From<Dual<T>> for DualN<T, 1> {
    fn from(x: Dual<T>) -> Self {
        Self::new(x.value, [x.derivative])
    }
}

impl<T> From<DualN<T, 1>> for Dual<T> {
    fn from(x: DualN<T, 1>) -> Self {
        let [derivative] = x.gradient;
        Self::new(x.value, derivative)
    }
}

impl<T: PairScalar, const N: usize> DualN<T, N> {
    /// A value independent of all seed directions.
    pub const fn constant(value: T) -> Self {
        Self::new(value, [const { T::PAIR_ZERO }; N])
    }

    /// Seed a single input with the coordinate direction at `index`.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] unless `index < N`.
    pub fn variable(value: T, index: usize) -> Result<Self, ConversionError> {
        let mut x = Self::constant(value);
        *x.gradient.get_mut(index).ok_or(ConversionError::Range)? = T::PAIR_ONE;
        Ok(x)
    }

    /// Seed all inputs with the rows of the identity matrix.
    pub fn variables(values: [T; N]) -> [Self; N] {
        let mut row = 0;
        values.map(|value| {
            let seed = array::from_fn(|col| {
                if row == col {
                    T::PAIR_ONE
                } else {
                    T::PAIR_ZERO
                }
            });
            row += 1;
            Self::new(value, seed)
        })
    }

    /// Combine corresponding directions while computing the value once.
    fn combine(&self, rhs: &Self, value: T, f: impl Fn(&T, &T) -> T) -> Self {
        let mut out = Self::constant(value);
        for ((d, dx), dy) in out
            .gradient
            .iter_mut()
            .zip(&self.gradient)
            .zip(&rhs.gradient)
        {
            *d = f(dx, dy);
        }
        out
    }
}

operators! {
    [T: PairScalar, const N: usize] DualN<T, N>, [];
    + |a, b| a.combine(b, a.value.clone() + b.value.clone(), |dx, dy| dx.clone() + dy.clone());
    - |a, b| a.combine(b, a.value.clone() - b.value.clone(), |dx, dy| dx.clone() - dy.clone());
    * |a, b| a.combine(b, a.value.clone() * b.value.clone(), |dx, dy| {
        T::sum_products(&a.value, dy, dx, &b.value)
    });
}

operators! {
    [T: PairScalar + Div<Output = T>, const N: usize] DualN<T, N>, [];
    / |a, b| a.combine(b, a.value.clone() / b.value.clone(), |dx, dy| {
        quotient_slope(a.value.clone(), dx.clone(), b.value.clone(), dy.clone())
    });
}

negate! {
    [T: PairScalar, const N: usize] DualN<T, N>, [];
    |a| DualN::new(-a.value.clone(), a.gradient.each_ref().map(|d| -d.clone()))
}
accumulate! {
    [T: PairScalar, const N: usize] DualN<T, N>, [];
    Self::constant(T::PAIR_ZERO), Self::constant(T::PAIR_ONE)
}

#[cfg(feature = "alloc")]
impl<const N: usize> DualN<Rational, N> {
    /// Exact division using the quotient rule in each direction.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::DivisionByZero`] for a zero divisor value.
    pub fn checked_div(&self, rhs: &Self) -> Result<Self, ConversionError> {
        let value = self.value.checked_div(&rhs.value)?;
        let mut out = Self::constant(value);
        for ((d, dx), dy) in out
            .gradient
            .iter_mut()
            .zip(&self.gradient)
            .zip(&rhs.gradient)
        {
            *d = (dx - &out.value * dy).checked_div(&rhs.value)?;
        }
        Ok(out)
    }
}

impl<T: PairScalar + DecimalArithmetic, const N: usize> DualN<T, N> {
    /// Whether both the value and every derivative are finite.
    pub fn is_finite(&self) -> bool {
        self.value.is_finite() && self.gradient.iter().all(|d| d.is_finite())
    }

    /// Require finite operands and a finite result in every direction.
    fn checked(
        &self,
        rhs: &Self,
        op: impl FnOnce(&Self, &Self) -> Self,
    ) -> Result<Self, ConversionError> {
        if !self.is_finite() || !rhs.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        let out = op(self, rhs);
        if !out.is_finite() {
            return Err(ConversionError::Range);
        }
        Ok(out)
    }

    /// Add finite operands, checking the value and all derivatives.
    ///
    /// # Errors
    ///
    /// Returns `NonFinite` for a nonfinite input and `Range` for a nonfinite result.
    pub fn checked_add(&self, rhs: &Self) -> Result<Self, ConversionError> {
        self.checked(rhs, |a, b| a + b)
    }

    /// Subtract finite operands, checking the value and all derivatives.
    ///
    /// # Errors
    ///
    /// Returns `NonFinite` for a nonfinite input and `Range` for a nonfinite result.
    pub fn checked_sub(&self, rhs: &Self) -> Result<Self, ConversionError> {
        self.checked(rhs, |a, b| a - b)
    }

    /// Multiply finite operands, checking the value and all derivatives.
    ///
    /// # Errors
    ///
    /// Returns `NonFinite` for a nonfinite input and `Range` for a nonfinite result.
    pub fn checked_mul(&self, rhs: &Self) -> Result<Self, ConversionError> {
        self.checked(rhs, |a, b| a * b)
    }

    /// Apply a chain rule independently to each seed, without repeating
    /// the elementary function or allocating a temporary vector.
    fn derivatives(
        &self,
        f: impl Fn(&T) -> Result<T, ConversionError>,
    ) -> Result<[T; N], ConversionError> {
        let mut gradient = [const { T::PAIR_ZERO }; N];
        for (d, seed) in gradient.iter_mut().zip(&self.gradient) {
            *d = f(seed)?;
        }
        Ok(gradient)
    }
}

impl<T: PairScalar + DecimalArithmetic + Div<Output = T>, const N: usize> DualN<T, N> {
    /// Divide finite operands, checking the value and all derivatives.
    ///
    /// # Errors
    ///
    /// Returns `DivisionByZero` for a zero divisor value, `NonFinite` for a
    /// nonfinite input and `Range` for a nonfinite result.
    pub fn checked_div(&self, rhs: &Self) -> Result<Self, ConversionError> {
        if rhs.value.is_zero() {
            return Err(ConversionError::DivisionByZero);
        }
        self.checked(rhs, |a, b| a / b)
    }
}

impl<T: PairScalar + DecimalArithmetic + DecimalExp, const N: usize> DualN<T, N> {
    /// Natural exponential with derivatives `exp(x) x′`.
    ///
    /// # Errors
    ///
    /// Propagates scalar exponential and multiplication errors.
    pub fn try_exp(&self) -> Result<Self, ConversionError> {
        let value = self.value.try_exp()?;
        let gradient = self.derivatives(|d| value.try_mul(d))?;
        Ok(Self::new(value, gradient))
    }

    /// Natural logarithm with derivatives `x′ / x` for positive inputs.
    ///
    /// # Errors
    ///
    /// Propagates scalar logarithm and division errors.
    pub fn try_ln(&self) -> Result<Self, ConversionError> {
        let value = self.value.try_ln()?;
        let gradient = self.derivatives(|d| d.try_div(&self.value))?;
        Ok(Self::new(value, gradient))
    }
}

impl<T: PairScalar + DecimalArithmetic + DecimalRoots, const N: usize> DualN<T, N> {
    /// Square root with derivatives `x′ / (2 √x)`. At positive zero
    /// a nonzero seed produces signed infinity and a zero seed produces NaN.
    ///
    /// # Errors
    ///
    /// Propagates scalar root and arithmetic errors.
    pub fn try_sqrt(&self) -> Result<Self, ConversionError> {
        let value = self.value.try_sqrt()?;
        let twice = value.try_add(&value)?;
        let gradient = self.derivatives(|d| d.try_div(&twice))?;
        Ok(Self::new(value, gradient))
    }
}

impl<T: PairScalar + DecimalArithmetic + DecimalTrig, const N: usize> DualN<T, N> {
    /// Sine in radians with derivatives `cos(x) x′`.
    ///
    /// # Errors
    ///
    /// Propagates scalar trigonometry and multiplication errors.
    pub fn try_sin(&self) -> Result<Self, ConversionError> {
        let (s, c) = self.value.try_sin_cos()?;
        Ok(Self::new(s, self.derivatives(|d| c.try_mul(d))?))
    }

    /// Cosine in radians with derivatives `−sin(x) x′`.
    ///
    /// # Errors
    ///
    /// Propagates scalar trigonometry, negation and multiplication errors.
    pub fn try_cos(&self) -> Result<Self, ConversionError> {
        let (s, c) = self.value.try_sin_cos()?;
        let neg_s = s.try_neg()?;
        Ok(Self::new(c, self.derivatives(|d| neg_s.try_mul(d))?))
    }
}

impl<T: PairScalar + DecimalArithmetic + DecimalFloat + DecimalTrig, const N: usize> DualN<T, N> {
    /// Tangent in radians with derivatives `x′ (1 + tan²(x))`.
    ///
    /// # Errors
    ///
    /// Propagates scalar tangent and arithmetic errors.
    pub fn try_tan(&self) -> Result<Self, ConversionError> {
        let value = self.value.try_tan()?;
        let gradient = match Dual::<T>::one_plus_square(&value)? {
            Some(factor) => self.derivatives(|d| d.try_mul(&factor))?,
            None => self.derivatives(|d| d.try_mul(&value)?.try_mul(&value))?,
        };
        Ok(Self::new(value, gradient))
    }

    /// Inverse tangent in radians with derivatives `x′ / (1 + x²)`.
    ///
    /// # Errors
    ///
    /// Propagates scalar inverse tangent and arithmetic errors.
    pub fn try_atan(&self) -> Result<Self, ConversionError> {
        let x = &self.value;
        let value = x.try_atan()?;
        let gradient = match Dual::<T>::one_plus_square(x)? {
            Some(factor) => self.derivatives(|d| d.try_div(&factor))?,
            None => self.derivatives(|d| d.try_div(x)?.try_div(x))?,
        };
        Ok(Self::new(value, gradient))
    }
}

impl<T: PairScalar + DecimalArithmetic + DecimalFloat + DecimalTrig + DecimalRoots, const N: usize>
    DualN<T, N>
{
    /// Divide by the same fused square-root factor in every direction.
    fn asin_gradient(&self, value: &T) -> Result<[T; N], ConversionError> {
        if value.is_nan() {
            return Ok(array::from_fn(|_| value.clone()));
        }
        let x = &self.value;
        let root = if Dual::<T>::negligible_square(x) {
            T::PAIR_ONE
        } else {
            x.try_neg()?.try_mul_add(x, &T::PAIR_ONE)?.try_sqrt()?
        };
        self.derivatives(|d| d.try_div(&root))
    }

    /// Inverse sine in radians with derivatives `x′ / √(1 − x²)`.
    /// At ±1 a nonzero seed produces signed infinity and a zero seed NaN.
    ///
    /// # Errors
    ///
    /// Propagates scalar inverse sine, root and arithmetic errors.
    pub fn try_asin(&self) -> Result<Self, ConversionError> {
        let value = self.value.try_asin()?;
        let gradient = self.asin_gradient(&value)?;
        Ok(Self::new(value, gradient))
    }

    /// Inverse cosine in radians with derivatives `−x′ / √(1 − x²)`.
    ///
    /// # Errors
    ///
    /// Propagates scalar inverse cosine, root and arithmetic errors.
    pub fn try_acos(&self) -> Result<Self, ConversionError> {
        let value = self.value.try_acos()?;
        let mut gradient = self.asin_gradient(&value)?;
        for d in &mut gradient {
            *d = d.try_neg()?;
        }
        Ok(Self::new(value, gradient))
    }
}
