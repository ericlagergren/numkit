//! Two nilpotent directions with a nonzero product.

use core::ops::Div;

use super::{PairScalar, quotient_slope};
#[cfg(feature = "alloc")]
use crate::Rational;
use crate::{
    ConversionError, DecimalArithmetic, DecimalExp, DecimalRoots, DecimalTrig,
    operators::{accumulate, negate, operators},
};

/// A scalar with two first directional derivatives and their mixed
/// derivative. Represents `value + first ε + second η + mixed εη`, where
/// ε² = η² = 0. There is no factorial scaling, even for a repeated
/// direction. For zero input mixed terms, the output mixed term is
/// `uᵀ H v` for the two input seed vectors u and v and the Hessian H.
///
/// ```
/// use numkit::{HyperDual, d64, dec};
/// let [x, y] = HyperDual::variables([dec!(2 as d64), dec!(3 as d64)], 0, 1)?;
/// let z = x * x * y;
/// assert_eq!(z.value, dec!(12 as d64));
/// assert_eq!(z.first, dec!(12 as d64));
/// assert_eq!(z.second, dec!(4 as d64));
/// assert_eq!(z.mixed, dec!(4 as d64));
/// # Ok::<(), numkit::ConversionError>(())
/// ```
///
/// Arithmetic uses [`PairScalar`] operations with staged rounding.
/// Intermediate derivatives can overflow even when a final result fits.
/// Singularities follow scalar arithmetic. For rational components use
/// `checked_div` to reject zero without panicking.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct HyperDual<T> {
    /// Function value.
    pub value: T,
    /// Coefficient of ε.
    pub first: T,
    /// Coefficient of η.
    pub second: T,
    /// Coefficient of εη.
    pub mixed: T,
}

impl<T> HyperDual<T> {
    /// Construct from arbitrary directions, including a mixed term.
    pub const fn new(value: T, first: T, second: T, mixed: T) -> Self {
        Self {
            value,
            first,
            second,
            mixed,
        }
    }
}

impl<T: PairScalar> HyperDual<T> {
    /// A constant with zero derivatives.
    pub const fn constant(value: T) -> Self {
        Self::new(value, T::PAIR_ZERO, T::PAIR_ZERO, T::PAIR_ZERO)
    }

    /// Seed both directions on one variable for a second derivative.
    pub const fn variable(value: T) -> Self {
        Self::new(value, T::PAIR_ONE, T::PAIR_ONE, T::PAIR_ZERO)
    }

    /// Seed coordinates i and j to evaluate a Hessian entry. Choose
    /// equal indices for a diagonal entry.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] for an index outside the array.
    pub fn variables<const N: usize>(
        values: [T; N],
        i: usize,
        j: usize,
    ) -> Result<[Self; N], ConversionError> {
        let mut out = values.map(Self::constant);
        out.get_mut(i).ok_or(ConversionError::Range)?.first = T::PAIR_ONE;
        out.get_mut(j).ok_or(ConversionError::Range)?.second = T::PAIR_ONE;
        Ok(out)
    }

    /// Evaluate the symmetric Hessian of a twice continuously
    /// differentiable scalar function. Calls `f` once per upper triangular
    /// entry in row order, including the diagonal. The lower triangle
    /// copies the upper one. Use the same function on every call.
    /// Empty input makes no calls. The result occupies inline storage.
    ///
    /// # Errors
    ///
    /// Propagates the first callback error. Check nonfinite components
    /// inside the callback if they should be errors.
    pub fn hessian<const N: usize>(
        values: &[T; N],
        mut f: impl FnMut([Self; N]) -> Result<Self, ConversionError>,
    ) -> Result<[[T; N]; N], ConversionError> {
        let mut h = [const { [const { T::PAIR_ZERO }; N] }; N];
        for i in 0..N {
            let (previous, remaining) = h.split_at_mut(i);
            let row = remaining.first_mut().ok_or(ConversionError::Range)?;
            for (j, cell) in row.iter_mut().enumerate() {
                *cell = if let Some(prev) = previous.get(j) {
                    prev.get(i).ok_or(ConversionError::Range)?.clone()
                } else {
                    f(Self::variables(values.clone(), i, j)?)?.mixed
                };
            }
        }
        Ok(h)
    }

    /// Apply a scalar function given its value, slope and second
    /// derivative at the current value. Includes the contribution
    /// from any incoming mixed derivative.
    pub fn chain(&self, value: T, slope: T, curvature: T) -> Self {
        let first = slope.clone() * self.first.clone();
        let second = slope.clone() * self.second.clone();
        let cross = self.first.clone() * self.second.clone();
        let mixed = T::sum_products(&slope, &self.mixed, &curvature, &cross);
        Self::new(value, first, second, mixed)
    }

    /// Combine components for linear operations.
    fn zip(&self, rhs: &Self, op: impl Fn(T, T) -> T) -> Self {
        Self::new(
            op(self.value.clone(), rhs.value.clone()),
            op(self.first.clone(), rhs.first.clone()),
            op(self.second.clone(), rhs.second.clone()),
            op(self.mixed.clone(), rhs.mixed.clone()),
        )
    }
}

operators! {
    [T: PairScalar] HyperDual<T>, [];
    + |a,b| a.zip(b, |x,y| x+y);
    - |a,b| a.zip(b, |x,y| x-y);
    * |a,b| {
        let first = T::sum_products(&a.value, &b.first, &a.first, &b.value);
        let second = T::sum_products(&a.value, &b.second, &a.second, &b.value);
        let linear = T::sum_products(&a.value, &b.mixed, &a.mixed, &b.value);
        let cross = T::sum_products(&a.first, &b.second, &a.second, &b.first);
        HyperDual::new(a.value.clone() * b.value.clone(), first, second, linear + cross)
    };
}

operators! {
    [T: PairScalar + Div<Output=T>] HyperDual<T>, [];
    / |a,b| {
        let value = a.value.clone() / b.value.clone();
        let slope = |dx: &T, dy: &T| quotient_slope(a.value.clone(),dx.clone(),b.value.clone(),dy.clone());
        let first = slope(&a.first, &b.first);
        let second = slope(&a.second, &b.second);
        // Solve b q = a for q₁₂ after computing q, q₁ and q₂.
        let linear = T::difference_products(&a.mixed, &T::PAIR_ONE, &value, &b.mixed);
        let cross = T::sum_products(&first, &b.second, &second, &b.first);
        HyperDual::new(value, first, second, (linear - cross) / b.value.clone())
    };
}

negate! {
    [T: PairScalar] HyperDual<T>, [];
    |a| HyperDual::new(-a.value.clone(), -a.first.clone(), -a.second.clone(), -a.mixed.clone())
}

accumulate! {
    [T: PairScalar] HyperDual<T>, [];
    Self::constant(T::PAIR_ZERO), Self::constant(T::PAIR_ONE)
}

#[cfg(feature = "alloc")]
impl HyperDual<Rational> {
    /// Exact division using the mixed product rule.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::DivisionByZero`] for zero divisor value.
    pub fn checked_div(&self, rhs: &Self) -> Result<Self, ConversionError> {
        if rhs.value == Rational::ZERO {
            return Err(ConversionError::DivisionByZero);
        }
        Ok(self / rhs)
    }
}

impl<T: PairScalar + DecimalArithmetic> HyperDual<T> {
    /// Whether the value and all three derivatives are finite.
    pub fn is_finite(&self) -> bool {
        self.value.is_finite()
            && self.first.is_finite()
            && self.second.is_finite()
            && self.mixed.is_finite()
    }
}

impl<T: PairScalar + DecimalArithmetic + DecimalExp> HyperDual<T> {
    /// Natural exponential and both directional derivatives.
    ///
    /// # Errors
    ///
    /// Propagates scalar exponential errors.
    pub fn try_exp(&self) -> Result<Self, ConversionError> {
        let y = self.value.try_exp()?;
        Ok(self.chain(y.clone(), y.clone(), y))
    }

    /// Natural logarithm. The mixed term is (x₁₂ − x₁ x₂ / x) / x.
    ///
    /// # Errors
    ///
    /// Propagates scalar logarithm and arithmetic errors.
    pub fn try_ln(&self) -> Result<Self, ConversionError> {
        let x = &self.value;
        let y = x.try_ln()?;
        let first = self.first.try_div(x)?;
        let second = self.second.try_div(x)?;
        let cross = first.try_mul(&self.second)?;
        let mixed = self.mixed.try_sub(&cross)?.try_div(x)?;
        Ok(Self::new(y, first, second, mixed))
    }
}

impl<T: PairScalar + DecimalArithmetic + DecimalRoots> HyperDual<T> {
    /// Square root, differentiating the identity y² = x twice.
    ///
    /// # Errors
    ///
    /// Propagates scalar square root and arithmetic errors.
    pub fn try_sqrt(&self) -> Result<Self, ConversionError> {
        let y = self.value.try_sqrt()?;
        let twice = y.try_add(&y)?;
        let first = self.first.try_div(&twice)?;
        let second = self.second.try_div(&twice)?;
        let cross = first.try_mul(&second)?;
        let mixed = self
            .mixed
            .try_sub(&cross.try_add(&cross)?)?
            .try_div(&twice)?;
        Ok(Self::new(y, first, second, mixed))
    }
}

impl<T: PairScalar + DecimalArithmetic + DecimalTrig> HyperDual<T> {
    /// Sine of a radian argument.
    ///
    /// # Errors
    ///
    /// Propagates scalar trigonometric errors.
    pub fn try_sin(&self) -> Result<Self, ConversionError> {
        let (s, c) = self.value.try_sin_cos()?;
        Ok(self.chain(s.clone(), c, -s))
    }

    /// Cosine of a radian argument.
    ///
    /// # Errors
    ///
    /// Propagates scalar trigonometric errors.
    pub fn try_cos(&self) -> Result<Self, ConversionError> {
        let (s, c) = self.value.try_sin_cos()?;
        Ok(self.chain(c.clone(), -s, -c))
    }
}
