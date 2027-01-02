//! Currency-tagged amounts in whole minor units.
//!
//! The caller chooses the currency and the minor unit. A marker type can
//! identify one currency at compile time. An enum or code can identify a
//! currency at runtime, with equality checked before addition or subtraction.
//! Use a consistent tag and scale for each currency. The module supplies
//! neither a currency registry nor exchange rates.
//!
//! ```
//! use numkit::{Fixed128, Rounding};
//! use numkit_finance::money::{Money, MoneyError};
//!
//! type Cents = Money<[u8; 3], 2>;
//! let price = Fixed128::<3>::from_raw(10005);
//! let bill = Cents::from_fixed_rounded(*b"USD", price, Rounding::HalfEven)?;
//! let euro = Cents::from_minor(*b"EUR", 1);
//! assert_eq!(bill.checked_add(euro), Err(MoneyError::CurrencyMismatch));
//!
//! let mut payments = [bill; 3];
//! bill.allocate_into(&[1_u32, 1, 1], &mut payments)?;
//! assert_eq!(payments.map(Cents::minor_units), [334, 333, 333]);
//! assert!(payments.iter().all(|x| x.currency() == *b"USD"));
//! # Ok::<(), MoneyError>(())
//! ```

use core::{fmt, iter::FusedIterator, num::NonZeroUsize};

use numkit::{AllocationWeight, ConversionError, Fixed128, Rounding};

/// Reason a money operation failed.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum MoneyError {
    /// The two amounts carry different currency tags.
    CurrencyMismatch,
    /// Failure from the underlying decimal conversion, arithmetic or allocation.
    Decimal(ConversionError),
}

impl From<ConversionError> for MoneyError {
    fn from(error: ConversionError) -> Self {
        Self::Decimal(error)
    }
}

impl fmt::Display for MoneyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::CurrencyMismatch => f.write_str("different currencies"),
            Self::Decimal(error) => error.fmt(f),
        }
    }
}

impl core::error::Error for MoneyError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::CurrencyMismatch => None,
            Self::Decimal(error) => Some(error),
        }
    }
}

/// A signed `i128` count of minor units with currency tag `C`.
///
/// One minor unit is `10^(-S)` major units. For example, a scale of 2
/// counts hundredths, 0 counts whole units and −2 counts hundreds. The
/// caller is responsible for choosing an appropriate scale for the tag.
/// Use a zero-sized marker for compile-time separation of currencies.
///
/// ```compile_fail
/// use numkit_finance::money::Money;
/// #[derive(Clone, Copy, Eq, PartialEq)]
/// struct Dollar;
/// #[derive(Clone, Copy, Eq, PartialEq)]
/// struct Euro;
/// let a = Money::<Dollar, 2>::from_minor(Dollar, 150);
/// let b = Money::<Euro, 2>::from_minor(Euro, 50);
/// let _ = a.checked_add(b);
/// ```
///
/// Different scales require an explicit conversion.
///
/// ```compile_fail
/// use numkit_finance::money::Money;
/// let cents = Money::<_, 2>::from_minor(*b"USD", 100);
/// let dollars = Money::<_, 0>::from_minor(*b"USD", 1);
/// let _ = cents.checked_sub(dollars);
/// ```
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub struct Money<C, const S: i16> {
    /// Caller-defined currency identity.
    currency: C,
    /// Amount expressed in major units at scale S.
    amount: Fixed128<S>,
}

impl<C: Copy + Eq, const S: i16> Money<C, S> {
    /// Attach a currency to a decimal already expressed at the chosen scale.
    pub const fn new(currency: C, amount: Fixed128<S>) -> Self {
        Self { currency, amount }
    }

    /// Attach a currency to a signed count of minor units.
    pub const fn from_minor(currency: C, units: i128) -> Self {
        Self::new(currency, Fixed128::from_raw(units))
    }

    /// Currency tag supplied by the caller.
    pub const fn currency(self) -> C {
        self.currency
    }

    /// Decimal amount in major units.
    pub const fn amount(self) -> Fixed128<S> {
        self.amount
    }

    /// Signed count of minor units.
    pub const fn minor_units(self) -> i128 {
        self.amount.raw()
    }

    /// Convert a decimal amount in major units without rounding.
    ///
    /// # Errors
    ///
    /// Rejects fractional minor units and overflow.
    pub fn from_fixed_exact<const T: i16>(
        currency: C,
        amount: Fixed128<T>,
    ) -> Result<Self, MoneyError> {
        Ok(Self::new(currency, amount.rescale_exact()?))
    }

    /// Round once from the input scale to whole minor units.
    ///
    /// # Errors
    ///
    /// Rejects overflow of the rounded amount.
    pub fn from_fixed_rounded<const T: i16>(
        currency: C,
        amount: Fixed128<T>,
        mode: Rounding,
    ) -> Result<Self, MoneyError> {
        Ok(Self::new(currency, amount.checked_rescale(mode)?))
    }

    /// Add amounts in the same currency.
    ///
    /// # Errors
    ///
    /// Rejects a currency mismatch before checking for overflow.
    pub fn checked_add(self, rhs: Self) -> Result<Self, MoneyError> {
        if self.currency != rhs.currency {
            return Err(MoneyError::CurrencyMismatch);
        }
        Ok(Self::new(
            self.currency,
            self.amount.checked_add(rhs.amount)?,
        ))
    }

    /// Subtract amounts in the same currency.
    ///
    /// # Errors
    ///
    /// Rejects a currency mismatch before checking for overflow.
    pub fn checked_sub(self, rhs: Self) -> Result<Self, MoneyError> {
        if self.currency != rhs.currency {
            return Err(MoneyError::CurrencyMismatch);
        }
        Ok(Self::new(
            self.currency,
            self.amount.checked_sub(rhs.amount)?,
        ))
    }

    /// Multiply by a dimensionless factor and round once to whole minor units.
    ///
    /// # Errors
    ///
    /// Rejects overflow of the rounded product.
    pub fn checked_mul<const T: i16>(
        self,
        factor: Fixed128<T>,
        mode: Rounding,
    ) -> Result<Self, MoneyError> {
        Ok(Self::new(
            self.currency,
            self.amount.checked_mul_to(factor, mode)?,
        ))
    }

    /// Divide into equal shares whose total equals this amount. The first
    /// shares get any extra minor units, including for refunds.
    pub fn allocate_evenly(
        self,
        count: NonZeroUsize,
    ) -> impl ExactSizeIterator<Item = Self> + FusedIterator {
        self.amount
            .allocate_evenly(count)
            .map(move |amount| Self::new(self.currency, amount))
    }

    /// Divide into weighted shares without a temporary buffer. Every output
    /// receives this currency tag, replacing any previous tag. The shares
    /// sum to this amount exactly. The largest fractional remainders get
    /// the extra minor units, with earlier entries winning ties. Negating
    /// the amount negates every share.
    ///
    /// # Errors
    ///
    /// Leaves the output unchanged on unequal slice lengths, negative
    /// weights or zero total weight (including an empty slice).
    pub fn allocate_into<W: AllocationWeight>(
        self,
        weights: &[W],
        out: &mut [Self],
    ) -> Result<(), MoneyError> {
        self.amount
            .allocate_mapped(weights, out, |amount| Self::new(self.currency, amount))?;
        Ok(())
    }
}
