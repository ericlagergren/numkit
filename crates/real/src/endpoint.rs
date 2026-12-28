//! Endpoint operations specific to adaptive real evaluation.

use core::ops::Neg;

use numkit::{BigUint, Context, ConversionError, Decimal, FloatContext, Math, binary};

mod sealed {
    pub trait Sealed {}
    impl Sealed for numkit::Decimal {}
    impl Sealed for numkit::binary::Float {}
}

/// A supported representation for outward-rounded real bounds.
///
/// The context precision and the requested absolute width use the same
/// radix. The implementations are sealed to preserve enclosure guarantees.
pub trait RealEndpoint:
    sealed::Sealed + Math + From<i32> + From<u32> + From<f64> + Neg<Output = Self>
{
    /// Arithmetic used for directed rounding throughout a refinement pass.
    type Context: FloatContext<Value = Self>;
    /// Exact zero.
    const ZERO: Self = Self::Context::ZERO;
    /// Exact one.
    const ONE: Self = Self::Context::ONE;
    /// Exact spacing at the requested number of fractional places.
    ///
    /// # Errors
    ///
    /// Rejects an exponent beyond the representation's limits.
    fn unit(places: i32) -> Result<Self, ConversionError>;
}

impl RealEndpoint for Decimal {
    type Context = Context;

    fn unit(places: i32) -> Result<Self, ConversionError> {
        Ok(Self::new(1, places))
    }
}

impl RealEndpoint for binary::Float {
    type Context = binary::Context;

    fn unit(places: i32) -> Result<Self, ConversionError> {
        Self::from_parts(false, BigUint::ONE, -i64::from(places))
    }
}
