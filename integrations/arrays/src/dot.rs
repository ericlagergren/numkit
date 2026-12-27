//! Select the existing exact accumulator for each scalar family.
use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, Decimal, DecimalDot,
    DecimalOperand, DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, ExactDot, Fixed32, Fixed64,
    Fixed96, Fixed128, Fixed256, Numeric, NumericPrecision, Rational, Rational32, Rational64,
    Rational128, Rational256, RationalDot, Scaled96, Scaled128, Scaled256, SparseDot,
};

/// A finite scalar that can be represented exactly as a rational number.
pub trait GemmElement {
    /// Convert the numerical value, discarding the quantum and zero sign.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite values and decimal exponents outside the conversion budget.
    fn gemm_value(&self) -> Result<Rational, ConversionError>;
}

impl GemmElement for Decimal {
    fn gemm_value(&self) -> Result<Rational, ConversionError> {
        self.to_rational()
    }
}

impl GemmElement for Rational {
    fn gemm_value(&self) -> Result<Rational, ConversionError> {
        Ok(self.clone())
    }
}

/// Scalar that contributes an unrounded product to a numkit accumulator.
pub trait DotElement {
    /// Exact reduction state, empty by default.
    type Accumulator: Default;

    /// Add one product.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite operands and exhausted accumulator capacity.
    fn add_product(
        state: &mut Self::Accumulator,
        a: &Self,
        b: &Self,
    ) -> Result<(), ConversionError>;
}

macro_rules! bounded {
    ($dot:ident, $($t:ident $(<$($s:ident),+>)? $(where $p:ident)?),+ $(,)?) => {$(
        impl$(<$(const $s: i16),+>)? GemmElement for $t$(<$($s),+>)?
        $(where (): NumericPrecision<$p>)? {
            fn gemm_value(&self) -> Result<Rational, ConversionError> {
                self.as_decimal().to_rational()
            }
        }
        impl$(<$(const $s: i16),+>)? DotElement for $t$(<$($s),+>)?
        $(where (): NumericPrecision<$p>)? {
            type Accumulator = $dot<Self>;

            fn add_product(state: &mut Self::Accumulator, a: &Self, b: &Self) -> Result<(), ConversionError> {
                state.add_product(*a, *b)
            }
        }
    )+};
}

bounded!(
    ExactDot,
    Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
    Fixed32<S>, Fixed64<S>, Fixed96<S>, Fixed128<S>, Fixed256<S>, Numeric<P, S> where P,
);
bounded!(
    SparseDot,
    Compact64,
    Scaled96,
    Scaled128,
    Scaled256,
    DotNetDecimal
);

impl DotElement for Decimal {
    type Accumulator = DecimalDot;

    fn add_product(state: &mut DecimalDot, a: &Self, b: &Self) -> Result<(), ConversionError> {
        state.add_product(a, b)
    }
}

impl DotElement for Rational {
    type Accumulator = RationalDot;

    fn add_product(state: &mut RationalDot, a: &Self, b: &Self) -> Result<(), ConversionError> {
        state.add_product(a, b)
    }
}

macro_rules! rational {
    ($($t:ty),+) => {$(
        impl GemmElement for $t {
            fn gemm_value(&self) -> Result<Rational, ConversionError> {
                Ok(Rational::from(*self))
            }
        }
        impl DotElement for $t {
            type Accumulator = RationalDot;

            fn add_product(state: &mut RationalDot, a: &Self, b: &Self) -> Result<(), ConversionError> {
                state.add_product(&Rational::from(*a), &Rational::from(*b))
            }
        }
    )+};
}

rational!(Rational32, Rational64, Rational128, Rational256);
