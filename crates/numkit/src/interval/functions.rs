//! Reciprocals, cube roots, integral rounding, exponentials, logarithms
//! and integer powers.
//!
//! Every method here is monotone on each side of zero, so the bounds are
//! directed evaluations at endpoints. Only kernels that round the exact
//! result, or check an enclosure of it against the rounding boundaries,
//! qualify. Fixed-point elementary functions and `powi` round a guarded
//! approximation and therefore have no counterpart here.

#[cfg(feature = "alloc")]
mod shifted;

use super::{
    Ceiling, ConversionError, DecimalConvert, DecimalExpRound, DecimalInterchange, Floor, Interval,
    IntervalEndpoint, Rounding, finite,
};
use crate::{Bid32, Bid64, DecimalRound, Fixed32};

/// Bound 1/x for a nonzero endpoint. One might not fit the endpoint's grid.
/// Moving the numerator in the direction of the quotient keeps the bound
/// valid, and the final rounding yields the same endpoint. A negative scale
/// has |1/x| at most one unit, so both numerators give zero or one unit.
/// If one exceeds the range, so does the reciprocal of every endpoint.
pub(crate) fn reciprocal<T: IntervalEndpoint>(x: T, r: Rounding) -> Result<T, ConversionError> {
    let up = x.is_sign_negative() == (r == Floor);
    let one = T::try_from_rounded(&Bid32::ONE, if up { Ceiling } else { Floor })?;
    one.quotient_bound(x, r)
}

impl<T: IntervalEndpoint> Interval<T> {
    /// Enclose the reciprocal over a strictly positive or negative interval.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::DivisionByZero`] for an interval
    /// containing zero, including at an endpoint. Both bounds must fit.
    ///
    /// ```
    /// use numkit::{Fixed64, Interval};
    /// let x = Interval::new(Fixed64::<2>::from_raw(300), Fixed64::from_raw(700))?;
    /// assert_eq!(x.try_recip()?.to_string(), "[0.14, 0.34]");
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn try_recip(self) -> Result<Self, ConversionError> {
        if self.contains_zero() {
            return Err(ConversionError::DivisionByZero);
        }
        Self::new(reciprocal(self.hi, Floor)?, reciprocal(self.lo, Ceiling)?)
    }

    /// Enclose the real cube root, which is defined for either sign.
    ///
    /// # Errors
    ///
    /// Both outward bounds must fit.
    pub fn try_cbrt(self) -> Result<Self, ConversionError> {
        Self::new(
            self.lo.cube_root_bound(Floor)?,
            self.hi.cube_root_bound(Ceiling)?,
        )
    }
}

impl<T: IntervalEndpoint + DecimalRound> Interval<T> {
    /// Range of the values after rounding each to an integer.
    ///
    /// All ten modes are monotone, so the rounded endpoints are the exact
    /// extrema. The range also contains any integers between them.
    ///
    /// # Errors
    ///
    /// A rounded endpoint can exceed the fixed-point range.
    ///
    /// ```
    /// use numkit::{Fixed64, Interval, Rounding};
    /// let x = Interval::new(Fixed64::<1>::from_raw(-15), Fixed64::from_raw(25))?;
    /// assert_eq!(x.try_floor()?.to_string(), "[-2.0, 2.0]");
    /// assert_eq!(x.try_trunc()?.to_string(), "[-1.0, 2.0]");
    /// assert_eq!(x.try_round_to_int(Rounding::HalfUp)?.to_string(), "[-2.0, 3.0]");
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn try_round_to_int(self, mode: Rounding) -> Result<Self, ConversionError> {
        Self::new(
            self.lo.try_round_to_int(mode)?,
            self.hi.try_round_to_int(mode)?,
        )
    }

    /// Range of the greatest integers at most each value.
    ///
    /// # Errors
    ///
    /// The lower endpoint can round below the fixed-point minimum.
    pub fn try_floor(self) -> Result<Self, ConversionError> {
        self.try_round_to_int(Floor)
    }

    /// Range of the least integers at least each value.
    ///
    /// # Errors
    ///
    /// The upper endpoint can round above the fixed-point maximum.
    pub fn try_ceil(self) -> Result<Self, ConversionError> {
        self.try_round_to_int(Ceiling)
    }

    /// Range of the values with their fractional parts discarded.
    ///
    /// # Errors
    ///
    /// Propagates errors from the endpoint's integral conversion.
    pub fn try_trunc(self) -> Result<Self, ConversionError> {
        self.try_round_to_int(Rounding::Down)
    }
}

impl<T: DecimalExpRound> Interval<T> {
    /// Evaluate an increasing function at both endpoints.
    fn increasing(
        self,
        f: impl Fn(T, Rounding) -> (T, crate::Status),
    ) -> Result<Self, ConversionError> {
        Self::new(finite(f(self.lo, Floor))?, finite(f(self.hi, Ceiling))?)
    }

    /// Enclose two raised to each value.
    ///
    /// # Errors
    ///
    /// Rejects overflow and undecidable rounding.
    pub fn try_exp2(self) -> Result<Self, ConversionError> {
        self.increasing(T::exp2_round)
    }

    /// Enclose ten raised to each value using directed endpoint rounding.
    ///
    /// # Errors
    ///
    /// Rejects finite overflow and undecidable rounding.
    pub fn try_exp10(self) -> Result<Self, ConversionError> {
        self.increasing(T::exp10_round)
    }

    /// Enclose the natural exponential minus one, keeping relative
    /// precision near zero.
    ///
    /// # Errors
    ///
    /// Rejects overflow and undecidable rounding.
    pub fn try_exp_m1(self) -> Result<Self, ConversionError> {
        self.increasing(T::exp_m1_round)
    }

    /// Enclose the base-two logarithm on a strictly positive interval.
    ///
    /// # Errors
    ///
    /// Rejects nonpositive inputs and undecidable rounding.
    ///
    /// ```
    /// use numkit::{Bid32, ConversionError, Interval};
    /// let x: Interval<Bid32> = "[0.25, 10]".parse()?;
    /// assert_eq!(x.try_log2()?.to_string(), "[-2, 3.321929]");
    /// assert_eq!(x.try_log10()?.to_string(), "[-0.6020600, 1]");
    /// # Ok::<(), ConversionError>(())
    /// ```
    pub fn try_log2(self) -> Result<Self, ConversionError> {
        self.positive()?.increasing(T::log2_round)
    }

    /// Enclose the base-ten logarithm on a strictly positive interval.
    ///
    /// # Errors
    ///
    /// Rejects nonpositive inputs and undecidable rounding.
    pub fn try_log10(self) -> Result<Self, ConversionError> {
        self.positive()?.increasing(T::log10_round)
    }

    /// Enclose the natural logarithm of one plus each value.
    ///
    /// # Errors
    ///
    /// Rejects inputs at or below negative one and undecidable rounding.
    pub fn try_ln_1p(self) -> Result<Self, ConversionError> {
        if self.lo <= T::ONE.try_neg()? {
            return Err(ConversionError::Invalid);
        }
        self.increasing(T::ln_1p_round)
    }

    /// Domain of a logarithm.
    fn positive(self) -> Result<Self, ConversionError> {
        if self.lo <= T::ZERO {
            return Err(ConversionError::Invalid);
        }
        Ok(self)
    }
}

/// Bound a power at one endpoint. The word kernel resolves exact results
/// first and otherwise checks an enclosure (see docs/power.md).
///
/// Seven digits cannot hold every exponent. The 16-digit format holds both
/// operands exactly and contains the narrower grid, so rounding twice in
/// the same direction gives the same bound as rounding once.
fn power<T: DecimalInterchange>(x: T, n: i32, r: Rounding) -> Result<T, ConversionError> {
    let n = Fixed32::<0>::from_raw(n);
    if let Ok(y) = T::try_from_exact(&n) {
        return finite(x.pow_round(y, r));
    }
    let y = Bid64::try_from_exact(&n)?;
    let wide = finite(Bid64::try_from_exact(&x)?.pow_round(y, r))?;
    finite(T::try_from_with_status(&wide, r)?)
}

impl<T: DecimalInterchange> Interval<T> {
    /// Enclose an integer power of one variable. An even power of an
    /// interval crossing zero starts at zero. Any value to the power
    /// zero, including zero itself, gives one.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::DivisionByZero`] for a negative power
    /// of an interval containing zero. Rejects overflow and undecidable
    /// rounding.
    ///
    /// ```
    /// use numkit::{Bid64, ConversionError, Interval};
    /// let x: Interval<Bid64> = "[-2, 3]".parse()?;
    /// assert_eq!(x.try_powi(2)?.to_string(), "[0, 9]");
    /// assert_eq!(x.try_powi(3)?.to_string(), "[-8, 27]");
    /// assert_eq!(x.try_powi(-1), Err(ConversionError::DivisionByZero));
    /// # Ok::<(), ConversionError>(())
    /// ```
    pub fn try_powi(self, n: i32) -> Result<Self, ConversionError> {
        if n == 0 {
            return Self::singleton(T::ONE);
        }
        if n < 0 && self.contains_zero() {
            return Err(ConversionError::DivisionByZero);
        }
        // Even powers depend on the magnitude alone. On the remaining
        // domain the power then increases exactly for a positive exponent.
        let x = if n % 2 == 0 { self.try_abs()? } else { self };
        let (a, b) = if n > 0 { (x.lo, x.hi) } else { (x.hi, x.lo) };
        Self::new(power(a, n, Floor)?, power(b, n, Ceiling)?)
    }
}
