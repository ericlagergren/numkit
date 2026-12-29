//! Allocation-free control of IEEE word and fixed-point operations.

use crate::{DecimalInterchange, Rounding, Status};

/// Rounding direction, deferred traps and sticky status for BID, DPD
/// and signed fixed-point operations. The operand type supplies the
/// format. IEEE operations return their ordinary result even when the
/// trap mask matches. [`Self::fixed_add`], [`Self::fixed_sub`],
/// [`Self::fixed_mul`], [`Self::fixed_fma`], [`Self::fixed_mul_add_mul`],
/// [`Self::fixed_mul_sub_mul`], [`Self::fixed_div`], [`Self::fixed_mul_div`]
/// [`Self::fixed_rem`], [`Self::fixed_sqrt`], [`Self::fixed_scaleb`],
/// [`Self::fixed_quantize`] and [`Self::fixed_round_to_int`] report
/// checked fixed-point errors.
/// Use [`Self::checked`] for an automatic trap check at the end of a block.
/// Use [`Self::record`] to include a result from a directed math operation.
///
/// The remaining operations of the General Decimal Arithmetic specification,
/// such as [`Self::max`], [`Self::shift`] and [`Self::next_toward`], follow
/// that document. [Support](https://github.com/ericlagergren/numkit/blob/main/SUPPORT.md#general-decimal-arithmetic)
/// lists the few differences between the two standards.
///
/// ```
/// use numkit::{Bid64, InterchangeContext, Rounding, Status};
/// let mut cx = InterchangeContext::new(Rounding::Floor);
/// cx.traps = Status::DIVISION_BY_ZERO;
/// let x = cx.div(Bid64::ONE, Bid64::ZERO);
/// assert!(x.is_infinite());
/// assert_eq!(cx.check(), Err(Status::DIVISION_BY_ZERO));
/// ```
#[derive(Copy, Clone, Debug, Default)]
pub struct InterchangeContext {
    /// Direction for operations that round.
    pub rounding: Rounding,
    /// Conditions reported by [`Self::check`].
    pub traps: Status,
    /// Conditions accumulated since the last reset.
    flags: Status,
}

/// Forward each operation to its native stateless kernel.
macro_rules! operations {
    ($($(#[$doc:meta])* $name:ident ($($arg:ident : $ty:ty),*) => $method:ident;)*) => {$(
        $(#[$doc])*
        pub fn $name<T:DecimalInterchange>(&mut self, x:T, $($arg:$ty),*) -> T {
            self.record(x.$method($($arg,)* self.rounding))
        }
    )*};
}

impl InterchangeContext {
    /// Start with no flags or traps. The default mode is half-even.
    pub const fn new(rounding: Rounding) -> Self {
        Self {
            rounding,
            traps: Status::EMPTY,
            flags: Status::EMPTY,
        }
    }

    /// Lower regularized beta tail, recording flags. Arguments are (x, a, b).
    /// See [`DecimalInterchange::regularized_beta_round`] for the shape limit.
    pub fn regularized_beta<T: DecimalInterchange>(
        &mut self,
        x: T,
        a: impl crate::DecimalEncoding<Bits = T::Bits>,
        b: impl crate::DecimalEncoding<Bits = T::Bits>,
    ) -> T {
        self.record(x.regularized_beta_round(a, b, self.rounding))
    }

    /// Upper regularized beta tail, recording flags. Arguments are (x, a, b).
    /// See [`DecimalInterchange::regularized_beta_complement_round`] for the shape limit.
    pub fn regularized_beta_complement<T: DecimalInterchange>(
        &mut self,
        x: T,
        a: impl crate::DecimalEncoding<Bits = T::Bits>,
        b: impl crate::DecimalEncoding<Bits = T::Bits>,
    ) -> T {
        self.record(x.regularized_beta_complement_round(a, b, self.rounding))
    }

    /// Lower regularized incomplete gamma P(a, x), recording flags.
    /// See [`DecimalInterchange::gamma_p_round`] for the shape limit.
    pub fn gamma_p<T: DecimalInterchange>(
        &mut self,
        a: T,
        x: impl crate::DecimalEncoding<Bits = T::Bits>,
    ) -> T {
        self.record(a.gamma_p_round(x, self.rounding))
    }

    /// Upper regularized incomplete gamma Q(a, x), recording flags.
    /// See [`DecimalInterchange::gamma_q_round`] for the shape limit.
    pub fn gamma_q<T: DecimalInterchange>(
        &mut self,
        a: T,
        x: impl crate::DecimalEncoding<Bits = T::Bits>,
    ) -> T {
        self.record(a.gamma_q_round(x, self.rounding))
    }

    /// Return Γ′(x)/Γ(x), recording flags.
    /// See [`DecimalInterchange::digamma_round`] for the domain.
    pub fn digamma<T: DecimalInterchange>(&mut self, x: T) -> T {
        self.record(x.digamma_round(self.rounding))
    }

    /// Return (ln|Γ(x)|, sign Γ(x)), recording flags.
    /// See [`DecimalInterchange::log_gamma_round`] for the domain.
    pub fn log_gamma<T: DecimalInterchange>(&mut self, x: T) -> (T, i8) {
        self.record(x.log_gamma_round(self.rounding))
    }

    /// Raise a word to a power, keeping the encoding of the base.
    pub fn pow<T: DecimalInterchange>(
        &mut self,
        x: T,
        y: impl crate::DecimalEncoding<Bits = T::Bits>,
    ) -> T {
        self.record(x.pow_round(y, self.rounding))
    }

    /// IEEE 754 powr, keeping the encoding of the base and recording flags.
    /// See [`DecimalInterchange::powr_round`] for the domain.
    pub fn powr<T: DecimalInterchange>(
        &mut self,
        x: T,
        y: impl crate::DecimalEncoding<Bits = T::Bits>,
    ) -> T {
        self.record(x.powr_round(y, self.rounding))
    }

    /// Real rational power, recording flags.
    /// See [`DecimalInterchange::pow_ratio_round`] for the domain.
    pub fn pow_ratio<T: DecimalInterchange>(
        &mut self,
        x: T,
        numerator: i32,
        denominator: u32,
    ) -> T {
        self.record(x.pow_ratio_round(numerator, denominator, self.rounding))
    }

    /// Real nth root, recording flags.
    /// See [`DecimalInterchange::nth_root_round`] for the domain.
    pub fn nth_root<T: DecimalInterchange>(&mut self, x: T, n: u32) -> T {
        self.record(x.nth_root_round(n, self.rounding))
    }

    /// Reciprocal of the real nth root, recording flags.
    pub fn recip_nth_root<T: DecimalInterchange>(&mut self, x: T, n: u32) -> T {
        self.record(x.recip_nth_root_round(n, self.rounding))
    }

    /// Growth (1 + x)^n, recording flags.
    /// See [`DecimalInterchange::compound_round`] for the domain.
    pub fn compound<T: DecimalInterchange>(&mut self, x: T, n: i32) -> T {
        self.record(x.compound_round(n, self.rounding))
    }

    /// Compound increment (1 + x)^n − 1, recording flags.
    pub fn compound_m1<T: DecimalInterchange>(&mut self, x: T, n: i32) -> T {
        self.record(x.compound_m1_round(n, self.rounding))
    }

    /// Merge conditions, including those from another calculation.
    pub const fn raise(&mut self, status: Status) {
        self.flags.0 |= status.0;
    }

    /// Merge a stateless operation's flags into this context and return
    /// its value. The operation has already rounded, so pass the context's
    /// rounding mode to the operation itself.
    ///
    /// ```
    /// use numkit::{InterchangeContext, Rounding, Status, d64};
    ///
    /// let mut ctx = InterchangeContext::new(Rounding::Floor);
    /// let x = ctx.record(d64::ZERO.ln_round(ctx.rounding));
    /// assert_eq!(x, d64::NEG_INFINITY);
    /// assert_eq!(ctx.status(), Status::DIVISION_BY_ZERO);
    /// ```
    pub fn record<T>(&mut self, (value, flags): (T, Status)) -> T {
        self.raise(flags);
        value
    }

    /// All accumulated conditions, independent of the trap mask.
    pub const fn status(&self) -> Status {
        self.flags
    }

    /// Return and clear the flags. Preserve the trap mask and rounding.
    pub const fn clear_status(&mut self) -> Status {
        core::mem::replace(&mut self.flags, Status::EMPTY)
    }

    /// Inspect accumulated trapped conditions without clearing flags.
    ///
    /// # Errors
    ///
    /// Returns the set of conditions that match the trap mask.
    pub const fn check(&self) -> Result<(), Status> {
        self.flags.check_traps(self.traps)
    }

    /// Start a child calculation with inherited settings and empty flags.
    /// On normal return, merge its remaining flags and return them separately.
    /// A repeated condition is observable even if the parent already raised it.
    /// Changes to the child's settings stay local.
    ///
    /// ```
    /// use numkit::{InterchangeContext, Rounding, Status, d64};
    ///
    /// let mut ctx = InterchangeContext::new(Rounding::Floor);
    /// ctx.raise(Status::INEXACT);
    /// let (value, flags) = ctx.scope(|child| {
    ///     child.rounding = Rounding::Ceiling;
    ///     child.div(d64::ONE, d64::ZERO)
    /// });
    /// assert_eq!(value, d64::INFINITY);
    /// assert_eq!(flags, Status::DIVISION_BY_ZERO);
    /// assert_eq!(ctx.status(), Status::INEXACT | flags);
    /// assert_eq!(ctx.rounding, Rounding::Floor);
    /// ```
    pub fn scope<T>(&mut self, f: impl FnOnce(&mut Self) -> T) -> (T, Status) {
        let mut child = Self {
            flags: Status::EMPTY,
            ..*self
        };
        let value = f(&mut child);
        self.raise(child.flags);
        (value, child.flags)
    }

    /// Run a group of operations with a fresh status and check its traps.
    /// Merge the block's flags into this context even on error.
    ///
    /// # Errors
    ///
    /// Reports new conditions selected by the parent trap mask.
    ///
    /// ```
    /// use numkit::{Bid64, InterchangeContext, Rounding, Status};
    /// let mut cx = InterchangeContext::new(Rounding::Floor);
    /// cx.traps = Status::DIVISION_BY_ZERO;
    /// let result = cx.checked(|c| c.record(Bid64::ZERO.ln_round(c.rounding)));
    /// assert_eq!(result, Err(Status::DIVISION_BY_ZERO));
    /// ```
    pub fn checked<T>(&mut self, f: impl FnOnce(&mut Self) -> T) -> Result<T, Status> {
        let (value, flags) = self.scope(f);
        flags.check_traps(self.traps)?;
        Ok(value)
    }

    /// Compute `x * factor / divisor` and record only the final conditions.
    pub fn mul_div<T: DecimalInterchange>(
        &mut self,
        x: T,
        factor: impl crate::DecimalEncoding<Bits = T::Bits>,
        divisor: impl crate::DecimalEncoding<Bits = T::Bits>,
    ) -> T {
        self.record(x.mul_div_round(factor, divisor, self.rounding))
    }

    operations! {
        /// Add two values.
        add(y:T) => add_round;
        /// Subtract the second value.
        sub(y:T) => sub_round;
        /// Multiply two values.
        mul(y:T) => mul_round;
        /// Divide `x` by `y` with the context's rounding direction and record
        /// the conditions. A zero divisor can produce infinity or NaN. Check
        /// [`Self::status`] to distinguish the cases.
        ///
        /// ```
        /// use numkit::{InterchangeContext, Status, d64};
        ///
        /// let mut ctx = InterchangeContext::default();
        /// assert_eq!(ctx.div(d64::ONE, d64::ZERO), d64::INFINITY);
        /// assert_eq!(ctx.clear_status(), Status::DIVISION_BY_ZERO);
        /// assert!(ctx.div(d64::ZERO, d64::ZERO).is_nan());
        /// assert!(ctx.status().contains(Status::INVALID_OPERATION));
        /// ```
        div(y:T) => div_round;
        /// Remainder using a truncating quotient.
        rem(y:T) => rem_round;
        /// Fused multiply-add with a single rounding.
        fma(y:T,z:T) => mul_add_round;
        /// Compute `x * y + z * w` with a single rounding.
        mul_add_mul(y:T,z:T,w:T) => mul_add_mul_round;
        /// Compute `x * y - z * w` with a single rounding.
        mul_sub_mul(y:T,z:T,w:T) => mul_sub_mul_round;
        /// Square root in the selected direction.
        sqrt() => sqrt_round;
        /// Scale by a power of ten.
        scaleb(power:i32) => scaleb_round;
        /// Round `x` to exponent `-scale`, appending zeros when needed.
        /// If the resulting coefficient would exceed the format precision,
        /// return NaN and signal [`Status::INVALID_OPERATION`].
        ///
        /// ```
        /// use numkit::{InterchangeContext, Status, d32, dec};
        ///
        /// let mut ctx = InterchangeContext::default();
        /// assert_eq!(ctx.quantize(dec!(1.245 as d32), 2), dec!(1.24 as d32));
        /// assert!(ctx.clear_status().contains(Status::INEXACT));
        /// assert!(ctx.quantize(d32::ONE, 7).is_nan());
        /// assert!(ctx.status().contains(Status::INVALID_OPERATION));
        /// ```
        quantize(scale:i64) => quantize_round;
        /// Round to a whole number.
        round_to_int() => round_to_int;
    }

    /// Gaussian error function, recording flags.
    pub fn erf<T: crate::DecimalGaussianRound>(&mut self, x: T) -> T {
        self.record(x.erf_round(self.rounding))
    }

    /// Complementary error function, recording flags.
    pub fn erfc<T: crate::DecimalGaussianRound>(&mut self, x: T) -> T {
        self.record(x.erfc_round(self.rounding))
    }

    /// Inverse error function on [−1, 1], recording flags.
    pub fn erf_inv<T: crate::DecimalGaussianRound>(&mut self, x: T) -> T {
        self.record(x.erf_inv_round(self.rounding))
    }

    /// Inverse complementary error function on [0, 2], recording flags.
    pub fn erfc_inv<T: crate::DecimalGaussianRound>(&mut self, x: T) -> T {
        self.record(x.erfc_inv_round(self.rounding))
    }

    /// Standard normal quantile on [0, 1], recording flags.
    pub fn normal_inv<T: crate::DecimalGaussianRound>(&mut self, x: T) -> T {
        self.record(x.normal_inv_round(self.rounding))
    }

    /// Standard normal cumulative probability, recording flags.
    pub fn normal_cdf<T: crate::DecimalGaussianRound>(&mut self, x: T) -> T {
        self.record(x.normal_cdf_round(self.rounding))
    }

    /// Standard normal survival probability, recording flags.
    pub fn normal_sf<T: crate::DecimalGaussianRound>(&mut self, x: T) -> T {
        self.record(x.normal_sf_round(self.rounding))
    }

    /// Standard normal density, recording flags.
    pub fn normal_pdf<T: crate::DecimalGaussianRound>(&mut self, x: T) -> T {
        self.record(x.normal_pdf_round(self.rounding))
    }

    /// Compute the logarithm of `x` to the supplied base, preserving
    /// the encoding of `x`. Record the operation's conditions.
    ///
    /// ```
    /// use numkit::{Bid64, Dpd64, InterchangeContext, Status};
    /// let mut cx = InterchangeContext::default();
    /// let x = cx.log_base("27".parse::<Bid64>()?, "9".parse::<Dpd64>()?);
    /// assert_eq!(x, "1.5".parse::<Bid64>()?);
    /// assert_eq!(cx.status(), Status::EMPTY);
    /// # Ok::<(), numkit::ParseError>(())
    /// ```
    pub fn log_base<T: crate::DecimalExpRound>(
        &mut self,
        x: T,
        base: impl crate::DecimalEncoding<Bits = T::Bits>,
    ) -> T {
        self.record(x.log_base_round(base, self.rounding))
    }
}

/// Verify the production state transitions for arbitrary masks, including
/// overlap between the parent, two nested children and the trap mask.
#[cfg(kani)]
#[kani::proof]
fn interchange_scope_flags() {
    let (a, b, c, t): (u16, u16, u16, u16) = kani::any();
    let mut env = InterchangeContext::new(Rounding::Floor);
    env.traps = Status(t);
    env.raise(Status(a));
    let (inner, outer) = env.scope(|cx| {
        cx.raise(Status(b));
        cx.traps = Status::EMPTY;
        cx.rounding = Rounding::Up;
        cx.scope(|nested| nested.record(((), Status(c)))).1
    });
    assert_eq!(inner.0, c);
    assert_eq!(outer.0, b | c);
    assert_eq!(env.traps.0, t);
    assert_eq!(env.rounding, Rounding::Floor);
    let expected = (a | b | c) & t;
    assert_eq!(env.check().is_ok(), expected == 0);
    assert_eq!(env.check().err().unwrap_or_default().0, expected);
    assert_eq!(env.clear_status().0, a | b | c);
    assert!(env.status().is_empty());
}
