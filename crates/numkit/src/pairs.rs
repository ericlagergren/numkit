//! Two-component arithmetic over a shared scalar interface.
//!
//! Dual stores a value and first derivative. Complex stores real and
//! imaginary components. Keep the product rule and complex product distinct
//! when sharing fused scalar operations between the two representations.

#[cfg(feature = "poly")]
mod algebraic;
#[cfg(feature = "apd")]
mod decimal;
mod hyperbolic;
mod power;
mod text;
use core::ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Sub, SubAssign};

pub use text::ComplexParseError;

#[cfg(feature = "apr")]
use crate::Rational;
use crate::{
    Arithmetic, ConversionError, DecimalInterchange, Exp, Hyperbolic, Roots, Rounding, Trig,
    operators::accumulate,
};
#[cfg(feature = "apd")]
use crate::{Context, Decimal};

mod complex_power;
mod gradient;
mod hyperdual;
pub use gradient::DualN;
pub use hyperdual::HyperDual;

/// Scalars for [`Dual`], [`DualN`] and [`Complex`]. IEEE decimals fuse each pair
/// of products before rounding. With `alloc`, both `Decimal` and
/// `Rational` support exact products within resource limits. Other
/// scalar types may use the default, unfused formulas.
pub trait PairScalar:
    Clone
    + PartialEq
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Neg<Output = Self>
{
    /// Additive identity.
    const PAIR_ZERO: Self;
    /// Multiplicative identity.
    const PAIR_ONE: Self;

    /// Multiply complex values at the scalar working precision during
    /// exponentiation. Allocating decimals bound the size of each iterate.
    #[doc(hidden)]
    fn power_product(x: &Complex<Self>, y: &Complex<Self>) -> Complex<Self> {
        x.clone() * y.clone()
    }

    /// Compute `a*b + c*d`.
    fn sum_products(a: &Self, b: &Self, c: &Self, d: &Self) -> Self {
        a.clone() * b.clone() + c.clone() * d.clone()
    }

    /// Compute `a*b - c*d`.
    fn difference_products(a: &Self, b: &Self, c: &Self, d: &Self) -> Self {
        a.clone() * b.clone() - c.clone() * d.clone()
    }

    /// Even decimal exponent to factor out before squaring components.
    #[doc(hidden)]
    fn pair_exponent(_a: &Self, _b: &Self) -> i32 {
        0
    }

    /// Multiply by ten raised to a power derived from `pair_exponent`.
    #[doc(hidden)]
    fn pair_scale(self, _power: i32) -> Self {
        self
    }

    /// Separate the decimal exponent when forming a power derivative.
    #[doc(hidden)]
    fn power_split(&self) -> (Self, i64) {
        let e = Self::pair_exponent(self, self);
        (self.clone().pair_scale(-e), i64::from(e))
    }

    /// Restore the combined exponent of a power derivative.
    #[doc(hidden)]
    fn power_scale(self, power: i64) -> Self {
        // Interchange exponents and their small multiples fit in i32.
        self.pair_scale(power as i32)
    }
}

impl<T> PairScalar for T
where
    T: DecimalInterchange + Add<Output = T> + Sub<Output = T> + Mul<Output = T> + Neg<Output = T>,
{
    const PAIR_ZERO: Self = T::ZERO;
    const PAIR_ONE: Self = T::ONE;

    fn sum_products(a: &Self, b: &Self, c: &Self, d: &Self) -> Self {
        a.mul_add_mul_round(*b, *c, *d, Rounding::HalfEven).0
    }

    fn difference_products(a: &Self, b: &Self, c: &Self, d: &Self) -> Self {
        a.mul_sub_mul_round(*b, *c, *d, Rounding::HalfEven).0
    }

    fn pair_exponent(a: &Self, b: &Self) -> i32 {
        if !a.is_finite() || !b.is_finite() || (a.is_zero() && b.is_zero()) {
            return 0;
        }
        let e = if a.is_zero() {
            b.adjusted()
        } else if b.is_zero() {
            a.adjusted()
        } else {
            a.adjusted().max(b.adjusted())
        };
        // Every interchange format has adjusted exponents fitting in i32.
        e as i32 & !1
    }

    fn pair_scale(self, power: i32) -> Self {
        if power == 0 {
            self
        } else {
            self.scaleb_round(power, Rounding::HalfEven).0
        }
    }
}

#[cfg(feature = "apb")]
impl PairScalar for crate::binary::Float {
    const PAIR_ZERO: Self = Self::ZERO;
    const PAIR_ONE: Self = Self::ONE;
    fn sum_products(a: &Self, b: &Self, c: &Self, d: &Self) -> Self {
        let mut cx = crate::binary::Context::UNLIMITED;
        cx.mul_add_mul(a, b, c, d)
    }
    fn difference_products(a: &Self, b: &Self, c: &Self, d: &Self) -> Self {
        let mut cx = crate::binary::Context::UNLIMITED;
        cx.mul_sub_mul(a, b, c, d)
    }
}

#[cfg(feature = "apd")]
impl PairScalar for Decimal {
    const PAIR_ZERO: Self = Self::ZERO;
    const PAIR_ONE: Self = Self::ONE;

    fn power_split(&self) -> (Self, i64) {
        if !self.is_finite() || self.is_zero() {
            return (self.clone(), 0);
        }
        let e = self.adjusted();
        let mut m = self.clone();
        m.exp -= e;
        (m, e)
    }

    fn power_scale(mut self, power: i64) -> Self {
        if power == 0 || !self.is_finite() {
            return self;
        }
        // Even the smallest nonzero normalized factor cannot undo a
        // shift beyond twice the exponent range. Bound the intermediate
        // before the context computes the number of digits to discard.
        let limit = 2 * crate::MAX_EXPONENT;
        self.exp += power.clamp(-limit, limit);
        let mut cx = Context::DEFAULT;
        cx.finish(self, false)
    }

    fn sum_products(a: &Self, b: &Self, c: &Self, d: &Self) -> Self {
        let mut cx = Context::UNLIMITED;
        cx.mul_add_mul(a, b, c, d)
    }

    fn difference_products(a: &Self, b: &Self, c: &Self, d: &Self) -> Self {
        let mut cx = Context::UNLIMITED;
        cx.mul_sub_mul(a, b, c, d)
    }

    fn power_product(x: &Complex<Self>, y: &Complex<Self>) -> Complex<Self> {
        let mut cx = Context::DEFAULT;
        Complex::new(
            cx.mul_sub_mul(&x.re, &y.re, &x.im, &y.im),
            cx.mul_add_mul(&x.re, &y.im, &x.im, &y.re),
        )
    }
}

#[cfg(feature = "apr")]
impl PairScalar for Rational {
    const PAIR_ZERO: Self = Self::ZERO;
    const PAIR_ONE: Self = Self::ONE;
}

/// A value and its first derivative, representing `value + derivative * ε`
/// where `ε² = 0`. Seed one variable with [`Dual::variable`] and all
/// independent constants with [`Dual::constant`]. Operations differentiate
/// the underlying functions, with scalar rounding at each step. They do
/// not differentiate the rounding itself.
///
/// Tangent, inverse trigonometric and hyperbolic derivatives use the
/// scalar working precision (the default context for `Decimal`). They
/// may neglect a term far below that precision in `1 ± t²`, or apply
/// large factors separately. Derivatives have no single-rounding guarantee.
///
/// ```
/// use numkit::{Dual, d128, dec};
/// let x = Dual::variable(dec!(3 as d128));
/// let y = x * x + x;
/// assert_eq!(y.value, dec!(12 as d128));
/// assert_eq!(y.derivative, dec!(7 as d128));
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Dual<T> {
    /// Function value.
    pub value: T,
    /// Derivative with respect to the seeded variable.
    pub derivative: T,
}

/// Cartesian complex number `re + im * i` with `i² = -1`.
///
/// Text uses `(real, imaginary)` with each component formatted by
/// `Display`. Parsing accepts whitespace around the pair and each
/// component, then calls the scalar parser. Its rounding rules apply.
/// Round trips require scalar text that contains no commas and can be
/// read back by that parser. Formatting writes directly to the output.
///
/// ```
/// use numkit::{Complex, d64};
/// let z = "(1.25, -0.00)".parse::<Complex<d64>>()?;
/// assert_eq!(z.to_string(), "(1.25, -0.00)");
/// # Ok::<(), numkit::ComplexParseError<numkit::ParseError>>(())
/// ```
///
/// Multiplication fuses each pair of products for IEEE components.
/// Division rescales finite IEEE operands before squaring. Elementary
/// operations and division may round intermediates. Nonfinite components
/// generally follow the scalar formulas. The tangent and hyperbolic
/// functions handle signed zeros on their axes explicitly.
///
/// With `alloc`, `Complex<AlgebraicReal>` supports exact component
/// equality and bounded arithmetic through `try_add`, `try_sub`,
/// `try_mul`, `try_div`, `try_conj` and `try_norm_sqr`.
///
/// ```
/// use numkit::{Complex, d64, dec};
/// let z = Complex::new(dec!(3 as d64), dec!(4 as d64));
/// assert_eq!(z.try_abs()?, dec!(5 as d64));
/// assert_eq!(z * z.conj(), Complex::new(dec!(25 as d64), d64::ZERO));
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Complex<T> {
    /// Real component.
    pub re: T,
    /// Imaginary component.
    pub im: T,
}

/// Forward borrowed operands and assignments to the operator on values.
macro_rules! borrowed {
    ($pair:ident, $trait:ident, $name:ident, $assign:ident, $method:ident, $($bound:tt)+) => {
        impl<T: Clone + $($bound)+> $trait<&Self> for $pair<T> {
            type Output = Self;
            fn $name(self, rhs: &Self) -> Self {
                self.$name(rhs.clone())
            }
        }

        impl<T: Clone + $($bound)+> $trait<$pair<T>> for &$pair<T> {
            type Output = $pair<T>;
            fn $name(self, rhs: $pair<T>) -> $pair<T> {
                self.clone().$name(rhs)
            }
        }

        impl<T: Clone + $($bound)+> $trait for &$pair<T> {
            type Output = $pair<T>;
            fn $name(self, rhs: Self) -> $pair<T> {
                self.clone().$name(rhs.clone())
            }
        }

        impl<T: Clone + $($bound)+> $assign for $pair<T> {
            fn $method(&mut self, rhs: Self) {
                *self = self.clone().$name(rhs);
            }
        }

        impl<T: Clone + $($bound)+> $assign<&Self> for $pair<T> {
            fn $method(&mut self, rhs: &Self) {
                *self = self.clone().$name(rhs.clone());
            }
        }
    };
}

/// Both algebras add and negate components independently.
macro_rules! linear {
    ($pair:ident, $x:ident, $y:ident) => {
        impl<T> $pair<T> {
            /// Construct from both components in field order.
            pub const fn new($x: T, $y: T) -> Self {
                Self { $x, $y }
            }
        }

        impl<T: Add<Output = T>> Add for $pair<T> {
            type Output = Self;
            fn add(self, rhs: Self) -> Self {
                Self::new(self.$x + rhs.$x, self.$y + rhs.$y)
            }
        }

        impl<T: Sub<Output = T>> Sub for $pair<T> {
            type Output = Self;
            fn sub(self, rhs: Self) -> Self {
                Self::new(self.$x - rhs.$x, self.$y - rhs.$y)
            }
        }

        impl<T: Neg<Output = T>> Neg for $pair<T> {
            type Output = Self;
            fn neg(self) -> Self {
                Self::new(-self.$x, -self.$y)
            }
        }

        impl<T: Clone + Neg<Output = T>> Neg for &$pair<T> {
            type Output = $pair<T>;
            fn neg(self) -> $pair<T> {
                -self.clone()
            }
        }

        borrowed!($pair, Add, add, AddAssign, add_assign, Add<Output = T>);
        borrowed!($pair, Sub, sub, SubAssign, sub_assign, Sub<Output = T>);
        borrowed!($pair, Mul, mul, MulAssign, mul_assign, PairScalar);
        borrowed!($pair, Div, div, DivAssign, div_assign, PairScalar + Div<Output = T>);
        accumulate!(
            [T: PairScalar] $pair<T>, [];
            Self::new(T::PAIR_ZERO, T::PAIR_ZERO), Self::new(T::PAIR_ONE, T::PAIR_ZERO)
        );
    };
}
linear!(Dual, value, derivative);
linear!(Complex, re, im);

impl<T: PairScalar> Dual<T> {
    /// Seed the independent variable with derivative one.
    pub const fn variable(value: T) -> Self {
        Self::new(value, T::PAIR_ONE)
    }

    /// A value independent of the variable.
    pub const fn constant(value: T) -> Self {
        Self::new(value, T::PAIR_ZERO)
    }
}

impl<T: PairScalar> Mul for Dual<T> {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        let derivative =
            T::sum_products(&self.value, &rhs.derivative, &self.derivative, &rhs.value);
        Self::new(self.value * rhs.value, derivative)
    }
}

/// Return (a*b ± c*d) / 10^e and e. Scale the products together so that
/// a small component can still contribute when its partner is large.
/// A zero product must not determine the scale of a nonzero one.
fn scaled_products<T: PairScalar>(a: T, b: T, c: T, d: T, subtract: bool) -> (T, i32) {
    fn exponents<T: PairScalar>(x: &T, y: &T) -> Option<(i32, i32)> {
        if *x == T::PAIR_ZERO || *y == T::PAIR_ZERO {
            return None;
        }
        let ey = T::pair_exponent(y, y);
        Some((T::pair_exponent(x, x) + ey, ey))
    }

    let left = exponents(&a, &b);
    let right = exponents(&c, &d);
    let e = left.max(right).map_or(0, |(sum, _)| sum);
    // Normalize the second factor and put the remaining shift on the
    // first. Each product has magnitude below 10^4 before fusion.
    let align = |x: T, y: T, scale: Option<(i32, i32)>| match scale {
        Some((_, ey)) => (x.pair_scale(ey - e), y.pair_scale(-ey)),
        None => (x, y),
    };
    let (a, b) = align(a, b, left);
    let (c, d) = align(c, d, right);
    let z = if subtract {
        T::difference_products(&a, &b, &c, &d)
    } else {
        T::sum_products(&a, &b, &c, &d)
    };
    (z, e)
}

/// Keep the determinant and denominator at independent scales for each
/// seed direction of a quotient.
fn quotient_slope<T: PairScalar + Div<Output = T>>(x: T, dx: T, y: T, dy: T) -> T {
    if dy == T::PAIR_ZERO {
        return dx / y;
    }
    let e = T::pair_exponent(&y, &y);
    let v = y.clone().pair_scale(-e);
    let (slope, k) = scaled_products(dx, y, x, dy, true);
    (slope / v.clone() / v).pair_scale(k - 2 * e)
}

impl<T: PairScalar + Div<Output = T>> Div for Dual<T> {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        let value = self.value.clone() / rhs.value.clone();
        let slope = quotient_slope(self.value, self.derivative, rhs.value, rhs.derivative);
        Self::new(value, slope)
    }
}

#[cfg(feature = "apr")]
impl Dual<Rational> {
    /// Divide exactly using the quotient rule.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::DivisionByZero`] for zero divisor value.
    pub fn checked_div(&self, rhs: &Self) -> Result<Self, ConversionError> {
        let value = self.value.checked_div(&rhs.value)?;
        let slope = &self.derivative - &value * &rhs.derivative;
        Ok(Self::new(value, slope.checked_div(&rhs.value)?))
    }
}

impl<T: Arithmetic + Exp> Dual<T> {
    /// Natural exponential and its derivative.
    ///
    /// # Errors
    ///
    /// Propagates scalar exponential and multiplication errors.
    pub fn try_exp(&self) -> Result<Self, ConversionError> {
        let value = self.value.try_exp()?;
        let slope = value.try_mul(&self.derivative)?;
        Ok(Self::new(value, slope))
    }

    /// Natural logarithm and its derivative on positive inputs.
    ///
    /// # Errors
    ///
    /// Propagates scalar logarithm and division errors.
    pub fn try_ln(&self) -> Result<Self, ConversionError> {
        Ok(Self::new(
            self.value.try_ln()?,
            self.derivative.try_div(&self.value)?,
        ))
    }
}

impl<T: Arithmetic + Roots> Dual<T> {
    /// Square root and its derivative on positive inputs.
    ///
    /// # Errors
    ///
    /// Propagates scalar root and arithmetic errors.
    pub fn try_sqrt(&self) -> Result<Self, ConversionError> {
        let value = self.value.try_sqrt()?;
        let slope = self.derivative.try_div(&value.try_add(&value)?)?;
        Ok(Self::new(value, slope))
    }
}

impl<T: Arithmetic + Trig> Dual<T> {
    /// Sine in radians and its derivative.
    ///
    /// # Errors
    ///
    /// Propagates scalar trigonometry and multiplication errors.
    pub fn try_sin(&self) -> Result<Self, ConversionError> {
        let (s, c) = self.value.try_sin_cos()?;
        Ok(Self::new(s, c.try_mul(&self.derivative)?))
    }

    /// Cosine in radians and its derivative.
    ///
    /// # Errors
    ///
    /// Propagates scalar trigonometry, negation and multiplication errors.
    pub fn try_cos(&self) -> Result<Self, ConversionError> {
        let (s, c) = self.value.try_sin_cos()?;
        Ok(Self::new(c, s.try_neg()?.try_mul(&self.derivative)?))
    }
}

impl<T: PairScalar + Arithmetic + crate::Neighbors> Dual<T> {
    /// The predecessor of one is 0.99…9 at the scalar working precision.
    /// Skip squares far below its last place. This also keeps Decimal's
    /// exact multiply-add from spanning an arbitrarily large exponent gap.
    fn negligible_square(x: &T) -> bool {
        x.is_zero() || (x.is_finite() && x.adjusted() < T::PAIR_ONE.next_down().exponent())
    }

    /// Skip the unit correction to x² when it is far below working precision.
    fn dominant_square(x: &T) -> bool {
        x.is_finite() && x.adjusted() >= -T::PAIR_ONE.next_down().exponent()
    }

    /// Fuse 1 − x² so rounding x² cannot erase the distance to an endpoint.
    fn one_minus_square(x: &T) -> Result<T, ConversionError> {
        if Self::negligible_square(x) {
            Ok(T::PAIR_ONE)
        } else {
            x.try_neg()?.try_mul_add(x, &T::PAIR_ONE)
        }
    }

    /// None means 1 is negligible beside x² at working precision. Apply the
    /// two factors separately so that the square itself need never fit.
    fn one_plus_square(x: &T) -> Result<Option<T>, ConversionError> {
        if Self::negligible_square(x) {
            Ok(Some(T::PAIR_ONE))
        } else if Self::dominant_square(x) {
            Ok(None)
        } else {
            x.try_mul_add(x, &T::PAIR_ONE).map(Some)
        }
    }
}

impl<T: PairScalar + Arithmetic + Trig + crate::Neighbors> Dual<T> {
    /// Tangent in radians, with derivative `x′ (1 + tan²(x))`.
    ///
    /// # Errors
    ///
    /// Propagates scalar tangent and arithmetic errors.
    pub fn try_tan(&self) -> Result<Self, ConversionError> {
        let value = self.value.try_tan()?;
        let slope = match Self::one_plus_square(&value)? {
            Some(factor) => self.derivative.try_mul(&factor)?,
            None => self.derivative.try_mul(&value)?.try_mul(&value)?,
        };
        Ok(Self::new(value, slope))
    }

    /// Inverse tangent in radians, with derivative `x′ / (1 + x²)`.
    ///
    /// # Errors
    ///
    /// Propagates scalar inverse tangent and arithmetic errors.
    pub fn try_atan(&self) -> Result<Self, ConversionError> {
        let x = &self.value;
        let value = x.try_atan()?;
        let slope = match Self::one_plus_square(x)? {
            Some(factor) => self.derivative.try_div(&factor)?,
            None => self.derivative.try_div(x)?.try_div(x)?,
        };
        Ok(Self::new(value, slope))
    }
}

impl<T: PairScalar + Arithmetic + Trig + crate::Neighbors + Roots> Dual<T> {
    /// Common factor for the inverse sine and cosine derivatives.
    fn asin_slope(&self, value: &T) -> Result<T, ConversionError> {
        if value.is_nan() {
            return Ok(value.clone());
        }
        let root = Self::one_minus_square(&self.value)?.try_sqrt()?;
        self.derivative.try_div(&root)
    }

    /// Inverse sine in radians, with derivative `x′ / √(1 − x²)`.
    ///
    /// At ±1 the denominator is positive zero. A nonzero seed gives
    /// infinity with the seed's sign and a zero seed gives NaN. Outside
    /// the real domain both components are NaN.
    ///
    /// # Errors
    ///
    /// Propagates scalar inverse sine, square root and arithmetic errors.
    pub fn try_asin(&self) -> Result<Self, ConversionError> {
        let value = self.value.try_asin()?;
        let slope = self.asin_slope(&value)?;
        Ok(Self::new(value, slope))
    }

    /// Inverse cosine in radians, with derivative `−x′ / √(1 − x²)`.
    ///
    /// At ±1 a nonzero seed gives infinity of the opposite sign and
    /// a zero seed gives NaN. Outside the real domain both components
    /// are NaN.
    ///
    /// # Errors
    ///
    /// Propagates scalar inverse cosine, square root and arithmetic errors.
    pub fn try_acos(&self) -> Result<Self, ConversionError> {
        let value = self.value.try_acos()?;
        let slope = self.asin_slope(&value)?.try_neg()?;
        Ok(Self::new(value, slope))
    }
}

impl<T: Neg<Output = T>> Complex<T> {
    /// Complex conjugate. For Cartesian boxes this reflects the imaginary
    /// center and preserves both radii.
    pub fn conj(self) -> Self {
        Self::new(self.re, -self.im)
    }
}

impl<T: PairScalar> Complex<T> {
    /// Squared modulus. Use [`Complex::try_abs`] to avoid overflowing
    /// the square when only the modulus is needed.
    pub fn norm_sqr(&self) -> T {
        T::sum_products(&self.re, &self.re, &self.im, &self.im)
    }

    /// Remove an even power of ten before forming squared components.
    fn normalize(self) -> (Self, i32) {
        let e = T::pair_exponent(&self.re, &self.im);
        (Self::new(self.re.pair_scale(-e), self.im.pair_scale(-e)), e)
    }
}

impl<T: PairScalar> Mul for Complex<T> {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self::new(
            T::difference_products(&self.re, &rhs.re, &self.im, &rhs.im),
            T::sum_products(&self.re, &rhs.im, &self.im, &rhs.re),
        )
    }
}

impl<T: PairScalar + Div<Output = T>> Div for Complex<T> {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        if rhs.im == T::PAIR_ZERO && rhs.re != T::PAIR_ZERO {
            return Self::new(self.re / rhs.re.clone(), self.im / rhs.re);
        }
        if rhs.re == T::PAIR_ZERO && rhs.im != T::PAIR_ZERO {
            return Self::new(self.im / rhs.im.clone(), -self.re / rhs.im);
        }
        let (b, y) = rhs.clone().normalize();
        let norm = b.norm_sqr();
        let (re, x) = scaled_products(
            self.re.clone(),
            rhs.re.clone(),
            self.im.clone(),
            rhs.im.clone(),
            false,
        );
        let (im, z) = scaled_products(self.im, rhs.re, self.re, rhs.im, true);
        Self::new(
            (re / norm.clone()).pair_scale(x - 2 * y),
            (im / norm).pair_scale(z - 2 * y),
        )
    }
}

#[cfg(feature = "apr")]
impl Complex<Rational> {
    /// Divide exactly by a nonzero complex rational.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::DivisionByZero`] when both divisor components are zero.
    pub fn checked_div(&self, rhs: &Self) -> Result<Self, ConversionError> {
        let n = rhs.norm_sqr();
        let z = self.clone() * rhs.clone().conj();
        Ok(Self::new(z.re.checked_div(&n)?, z.im.checked_div(&n)?))
    }
}

impl<T: Roots> Complex<T> {
    /// Modulus, using the scalar hypotenuse operation.
    ///
    /// # Errors
    ///
    /// Propagates scalar hypotenuse errors.
    pub fn try_abs(&self) -> Result<T, ConversionError> {
        self.re.try_hypot(&self.im)
    }
}

impl<T: Trig> Complex<T> {
    /// Principal argument in radians, following the scalar `atan2` convention.
    ///
    /// # Errors
    ///
    /// Propagates scalar angle errors.
    pub fn try_arg(&self) -> Result<T, ConversionError> {
        self.im.try_atan2(&self.re)
    }
}

impl<T: Arithmetic + Exp + Trig> Complex<T> {
    /// Complex exponential in Cartesian form.
    ///
    /// # Errors
    ///
    /// Propagates scalar exponential, trigonometry and multiplication errors.
    pub fn try_exp(&self) -> Result<Self, ConversionError> {
        let r = self.re.try_exp()?;
        let (s, c) = self.im.try_sin_cos()?;
        Ok(Self::new(r.try_mul(&c)?, r.try_mul(&s)?))
    }
}

impl<T: Roots + Trig + Exp + Arithmetic> Complex<T> {
    /// Principal logarithm, with imaginary part given by [`Complex::try_arg`].
    /// Factor out the larger component when the modulus overflows or is
    /// small enough that subnormal rounding could distort its logarithm.
    ///
    /// # Errors
    ///
    /// Propagates scalar arithmetic, hypotenuse, logarithm and angle errors.
    pub fn try_ln(&self) -> Result<Self, ConversionError> {
        let r = self.try_abs()?;
        // Keep the direct formula near the unit circle to avoid cancellation.
        // Every subnormal IEEE modulus squares to zero in its own format.
        let re = if self.re.is_finite()
            && self.im.is_finite()
            && !self.re.is_zero()
            && !self.im.is_zero()
            && (r.is_infinite() || (r.adjusted() < 0 && r.try_mul(&r)?.is_zero()))
        {
            let (a, b) = (self.re.try_abs()?, self.im.try_abs()?);
            let (hi, lo) = if a >= b { (a, b) } else { (b, a) };
            let ratio = lo.try_div(&hi)?;
            let one = hi.try_powi(0)?;
            hi.try_ln()?.try_add(&one.try_hypot(&ratio)?.try_ln()?)?
        } else {
            r.try_ln()?
        };
        Ok(Self::new(re, self.try_arg()?))
    }
}

impl<T: PairScalar + Arithmetic + Roots> Complex<T> {
    /// Principal square root. The imaginary part takes the sign of
    /// the input imaginary part, including a signed zero on the branch cut.
    ///
    /// # Errors
    ///
    /// Propagates scalar arithmetic and root errors.
    pub fn try_sqrt(&self) -> Result<Self, ConversionError> {
        if self.re.is_zero() && self.im.is_zero() {
            return Ok(Self::new(T::PAIR_ZERO, self.im.clone()));
        }
        let (z, e) = self.clone().normalize();
        let two = T::PAIR_ONE.try_add(&T::PAIR_ONE)?;
        // Compute the larger component first to avoid cancellation.
        let t = z
            .try_abs()?
            .try_add(&z.re.try_abs()?)?
            .try_div(&two)?
            .try_sqrt()?
            .pair_scale(e / 2);
        let u = self.im.try_div(&t.try_add(&t)?)?;
        Ok(if self.re.is_sign_negative() {
            Self::new(u.try_abs()?, t.try_copy_sign(&self.im)?)
        } else {
            Self::new(t, u)
        })
    }
}

impl<T: Arithmetic + Trig + Hyperbolic> Complex<T> {
    /// Complex sine in radians.
    ///
    /// # Errors
    ///
    /// Propagates scalar trigonometry and multiplication errors.
    pub fn try_sin(&self) -> Result<Self, ConversionError> {
        let (s, c) = self.re.try_sin_cos()?;
        Ok(Self::new(
            s.try_mul(&self.im.try_cosh()?)?,
            c.try_mul(&self.im.try_sinh()?)?,
        ))
    }

    /// Complex cosine in radians.
    ///
    /// # Errors
    ///
    /// Propagates scalar trigonometry, negation and multiplication errors.
    pub fn try_cos(&self) -> Result<Self, ConversionError> {
        let (s, c) = self.re.try_sin_cos()?;
        Ok(Self::new(
            c.try_mul(&self.im.try_cosh()?)?,
            s.try_neg()?.try_mul(&self.im.try_sinh()?)?,
        ))
    }
}

mod complex_inverse;
mod complex_trig;
