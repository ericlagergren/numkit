#![doc = include_str!("../README.md")]
#![no_std]
#![deny(
    clippy::indexing_slicing,
    clippy::missing_const_for_fn,
    clippy::missing_docs_in_private_items,
    clippy::missing_errors_doc,
    clippy::unreachable
)]
#![cfg_attr(not(test), deny(clippy::std_instead_of_core))]

#[cfg(feature = "apd")]
extern crate alloc;

pub mod money;
pub use money::{Money, MoneyError};

mod day_count;
pub use day_count::{CivilDate, DayCount};

#[cfg(feature = "apd")]
mod annuity;
#[cfg(feature = "apd")]
mod cash_flow;
#[cfg(feature = "apd")]
mod rates;
#[cfg(feature = "apd")]
mod support;

#[cfg(feature = "apd")]
pub use annuity::{
    future_value, future_value_due, payment, payment_due, present_value, present_value_due,
};
#[cfg(feature = "apd")]
pub use cash_flow::{
    bond::{BondMeasures, BondSettlement, CouponEntitlement, FirstCouponPeriod, FixedCouponBond},
    dated::{xirr, xnpv},
    irr, npv,
};
#[cfg(feature = "apd")]
use numkit::{Context, ConversionError, Decimal, Operand, RootBracket};
#[cfg(feature = "apd")]
pub use rates::{effective_rate, nominal_rate};

/// Financial rate, annuity, and cash-flow operations on [`numkit::Context`].
#[cfg(feature = "apd")]
pub trait ContextFinance {
    /// Convert a nominal annual rate compounded `periods` times per year to an effective annual rate.
    fn effective_rate(&mut self, rate: &impl Operand, periods: u32) -> Decimal;
    /// Convert an effective annual rate to a nominal annual rate compounded `periods` times per year.
    fn nominal_rate(&mut self, rate: &impl Operand, periods: u32) -> Decimal;
    /// Level payment at each period end for the given present principal.
    fn payment(&mut self, rate: &impl Operand, periods: u32, principal: &impl Operand) -> Decimal;
    /// Present value at time zero of level payments at each period end.
    fn present_value(
        &mut self,
        rate: &impl Operand,
        periods: u32,
        payment: &impl Operand,
    ) -> Decimal;
    /// Future value at period `periods` of level payments at each period end.
    fn future_value(
        &mut self,
        rate: &impl Operand,
        periods: u32,
        payment: &impl Operand,
    ) -> Decimal;
    /// Level payment at each period start for the given present principal.
    fn payment_due(
        &mut self,
        rate: &impl Operand,
        periods: u32,
        principal: &impl Operand,
    ) -> Decimal;
    /// Present value at time zero of level payments at each period start.
    fn present_value_due(
        &mut self,
        rate: &impl Operand,
        periods: u32,
        payment: &impl Operand,
    ) -> Decimal;
    /// Future value at period `periods` of level payments at each period start.
    fn future_value_due(
        &mut self,
        rate: &impl Operand,
        periods: u32,
        payment: &impl Operand,
    ) -> Decimal;
    /// Net present value of equally spaced payments starting at time zero.
    fn npv(&mut self, rate: &impl Operand, flows: &[Decimal]) -> Decimal;
    /// Net present value of dated payments using the supplied day-count convention.
    fn xnpv(
        &mut self,
        rate: &impl Operand,
        flows: &[(CivilDate, Decimal)],
        basis: DayCount,
    ) -> Decimal;
}

#[cfg(feature = "apd")]
impl ContextFinance for Context {
    fn effective_rate(&mut self, rate: &impl Operand, periods: u32) -> Decimal {
        effective_rate(self, rate, periods)
    }

    fn nominal_rate(&mut self, rate: &impl Operand, periods: u32) -> Decimal {
        nominal_rate(self, rate, periods)
    }

    fn payment(&mut self, rate: &impl Operand, periods: u32, principal: &impl Operand) -> Decimal {
        payment(self, rate, periods, principal)
    }

    fn present_value(
        &mut self,
        rate: &impl Operand,
        periods: u32,
        payment: &impl Operand,
    ) -> Decimal {
        present_value(self, rate, periods, payment)
    }

    fn future_value(
        &mut self,
        rate: &impl Operand,
        periods: u32,
        payment: &impl Operand,
    ) -> Decimal {
        future_value(self, rate, periods, payment)
    }

    fn payment_due(
        &mut self,
        rate: &impl Operand,
        periods: u32,
        principal: &impl Operand,
    ) -> Decimal {
        payment_due(self, rate, periods, principal)
    }

    fn present_value_due(
        &mut self,
        rate: &impl Operand,
        periods: u32,
        payment: &impl Operand,
    ) -> Decimal {
        present_value_due(self, rate, periods, payment)
    }

    fn future_value_due(
        &mut self,
        rate: &impl Operand,
        periods: u32,
        payment: &impl Operand,
    ) -> Decimal {
        future_value_due(self, rate, periods, payment)
    }

    fn npv(&mut self, rate: &impl Operand, flows: &[Decimal]) -> Decimal {
        npv(self, rate, flows)
    }

    fn xnpv(
        &mut self,
        rate: &impl Operand,
        flows: &[(CivilDate, Decimal)],
        basis: DayCount,
    ) -> Decimal {
        xnpv(self, rate, flows, basis)
    }
}

/// Internal rate of return operations on [`numkit::Decimal`].
#[cfg(feature = "apd")]
pub trait DecimalFinance {
    /// Bracket a periodic internal rate of return inside `[lower, upper]`.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError`] for invalid schedules, endpoints, or storage limits.
    fn irr(
        flows: &[Decimal],
        lower: Decimal,
        upper: Decimal,
        limit: u32,
    ) -> Result<RootBracket<Decimal>, ConversionError>;

    /// Bracket a dated internal rate of return inside `[lower, upper]`.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError`] for invalid schedules, endpoints, or storage limits.
    fn xirr(
        flows: &[(CivilDate, Decimal)],
        basis: DayCount,
        lower: Decimal,
        upper: Decimal,
        limit: u32,
    ) -> Result<RootBracket<Decimal>, ConversionError>;
}

#[cfg(feature = "apd")]
impl DecimalFinance for Decimal {
    fn irr(
        flows: &[Decimal],
        lower: Decimal,
        upper: Decimal,
        limit: u32,
    ) -> Result<RootBracket<Decimal>, ConversionError> {
        irr(flows, lower, upper, limit)
    }

    fn xirr(
        flows: &[(CivilDate, Decimal)],
        basis: DayCount,
        lower: Decimal,
        upper: Decimal,
        limit: u32,
    ) -> Result<RootBracket<Decimal>, ConversionError> {
        xirr(flows, basis, lower, upper, limit)
    }
}

/// Commonly used finance types, free functions, and extension traits.
pub mod prelude {
    #[cfg(feature = "apd")]
    pub use crate::{
        BondMeasures, BondSettlement, ContextFinance, CouponEntitlement, DecimalFinance,
        FirstCouponPeriod, FixedCouponBond, effective_rate, future_value, future_value_due, irr,
        nominal_rate, npv, payment, payment_due, present_value, present_value_due, xirr, xnpv,
    };
    pub use crate::{CivilDate, DayCount, Money, MoneyError};
}
