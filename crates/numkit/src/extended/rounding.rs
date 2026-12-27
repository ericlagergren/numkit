//! Decorated integer rounding on closed intervals, including unbounded rays.

use super::{
    Ceiling, ConversionError, Decoration, ExtendedInterval, Floor, IntervalEndpoint, Rounding,
};
use crate::DecimalRound;

/// Test whether the endpoint could be a jump. Two opposite nearest tie
/// rules disagree only at half integers. If the other choice overflows,
/// conservatively weaken the guarantee without rejecting the requested one.
fn boundary<T: IntervalEndpoint + DecimalRound>(x: T, rounded: T, mode: Rounding) -> bool {
    match mode {
        Rounding::HalfEven
        | Rounding::HalfDown
        | Rounding::HalfUp
        | Rounding::HalfFloor
        | Rounding::HalfCeiling => {
            match (
                x.try_round_to_int(Rounding::HalfFloor),
                x.try_round_to_int(Rounding::HalfCeiling),
            ) {
                (Ok(a), Ok(b)) => a != b,
                _ => true,
            }
        }
        Rounding::Down => x == rounded && !x.is_zero(),
        // ZeroFiveUp can also be constant across some integer boundaries.
        // Treat every integral endpoint as a potential jump in that mode.
        Rounding::Up | Rounding::ZeroFiveUp | Floor | Ceiling => x == rounded,
    }
}

impl<T: IntervalEndpoint + DecimalRound> ExtendedInterval<T> {
    /// Enclose the integers obtained by rounding every member of the input.
    /// An image spanning several integers is at most [`Decoration::Def`].
    /// A constant image touching a potential jump is at most
    /// [`Decoration::Dac`]. Empty inputs and NaI propagate unchanged.
    ///
    /// ```
    /// use numkit::{Decoration, ExtendedInterval, Fixed64};
    /// let f = Fixed64::<1>::from_raw;
    /// let x = ExtendedInterval::new(Some(f(19)), Some(f(21)));
    /// let y = x.try_floor()?;
    /// assert_eq!(y.bounds(), Some((Some(f(10)), Some(f(20)))));
    /// assert_eq!(y.decoration(), Decoration::Def);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Both finite rounded endpoints must fit the format.
    pub fn try_round_to_int(self, mode: Rounding) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.bounds else {
            return Ok(self);
        };
        let lower = lo.map(|x| x.try_round_to_int(mode)).transpose()?;
        let upper = hi.map(|x| x.try_round_to_int(mode)).transpose()?;
        let guarantee = match (lo, hi, lower, upper) {
            (Some(a), Some(b), Some(x), Some(y)) if x == y => {
                if boundary(a, x, mode) || boundary(b, y, mode) {
                    Decoration::Dac
                } else {
                    Decoration::Com
                }
            }
            _ => Decoration::Def,
        };
        Ok(Self::new(lower, upper).capped(guarantee.min(self.decoration)))
    }

    /// Enclose the floor of every member.
    ///
    /// # Errors
    ///
    /// A finite lower endpoint can round below the format minimum.
    pub fn try_floor(self) -> Result<Self, ConversionError> {
        self.try_round_to_int(Floor)
    }

    /// Enclose the ceiling of every member.
    ///
    /// # Errors
    ///
    /// A finite upper endpoint can round above the format maximum.
    pub fn try_ceil(self) -> Result<Self, ConversionError> {
        self.try_round_to_int(Ceiling)
    }

    /// Enclose truncation toward zero.
    ///
    /// # Errors
    ///
    /// Propagates any finite endpoint conversion error.
    pub fn try_trunc(self) -> Result<Self, ConversionError> {
        self.try_round_to_int(Rounding::Down)
    }
}
