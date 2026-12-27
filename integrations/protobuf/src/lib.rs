#![doc = include_str!("../README.md")]
#![no_std]

extern crate alloc;

use alloc::string::{String, ToString};

use numkit::{ConversionError, Decimal, DecimalConvert, DecimalOperand, Rounding};
use prost::{Message, Name};

/// The `google.type.Decimal` message.
///
/// The field holds whatever the peer sent. Reading checks it against the
/// grammar in [decimal.proto](https://github.com/googleapis/googleapis/blob/master/google/type/decimal.proto).
/// Equality compares text, so 2.5 and 2.50 differ.
#[derive(Clone, PartialEq, Eq, Hash, Message)]
pub struct GoogleDecimal {
    /// Decimal text. The default empty string means zero.
    #[prost(string, tag = "1")]
    pub value: String,
}

impl Name for GoogleDecimal {
    const NAME: &'static str = "Decimal";
    const PACKAGE: &'static str = "google.type";

    fn type_url() -> String {
        "type.googleapis.com/google.type.Decimal".into()
    }
}

impl GoogleDecimal {
    /// Write a number exactly, in the normalized form that the message
    /// definition recommends. Trailing zeros and the sign of zero remain.
    ///
    /// ```
    /// use numkit::Fixed64;
    /// use numkit_protobuf::GoogleDecimal;
    ///
    /// let price = GoogleDecimal::new(&Fixed64::<2>::from_raw(-1250))?;
    /// assert_eq!(price.value, "-12.50");
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::NonFinite`] for infinities and NaNs, which
    /// the grammar cannot express.
    pub fn new(value: &impl DecimalOperand) -> Result<Self, ConversionError> {
        let value = value.as_decimal();
        if !value.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        Ok(Self {
            value: value.to_string(),
        })
    }

    /// Read a number, rejecting any change in value.
    ///
    /// ```
    /// use numkit::{ConversionError, Fixed64};
    /// use numkit_protobuf::GoogleDecimal;
    ///
    /// let price = GoogleDecimal { value: "+1.2e1".into() };
    /// assert_eq!(price.to_exact::<Fixed64<2>>()?.raw(), 1200);
    /// let price = GoogleDecimal { value: "0.125".into() };
    /// assert_eq!(price.to_exact::<Fixed64<2>>(), Err(ConversionError::Inexact));
    /// # Ok::<(), ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for text outside the grammar or
    /// beyond the limits of [`Decimal`]. Also rejects values that do not
    /// fit T exactly.
    pub fn to_exact<T: DecimalConvert>(&self) -> Result<T, ConversionError> {
        T::try_from_exact(&self.parse()?)
    }

    /// Read a number, rounding once to the precision and scale of T.
    ///
    /// # Errors
    ///
    /// Rejects the same text as [`Self::to_exact`]. Fixed-point types also
    /// reject overflow. Floating-point types follow the rounding mode, so a
    /// large value can become infinite.
    pub fn to_rounded<T: DecimalConvert>(&self, mode: Rounding) -> Result<T, ConversionError> {
        T::try_from_rounded(&self.parse()?, mode)
    }

    /// The grammar is that of finite numkit literals plus the empty string.
    fn parse(&self) -> Result<Decimal, ConversionError> {
        if self.value.is_empty() {
            return Ok(Decimal::ZERO);
        }
        self.value
            .parse::<Decimal>()
            .ok()
            .filter(Decimal::is_finite)
            .ok_or(ConversionError::Invalid)
    }
}
