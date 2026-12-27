//! Elementary functions on finite BID and DPD balls.

use super::{Ball, ConversionError, DecimalExpRound, DecimalMean, Interval, IntervalEndpoint};
use crate::{DecimalHyperbolicRound, DecimalTrigRound};

/// Keep domains, interior extrema and directed endpoint rounding in Interval.
macro_rules! unary {
    ($($(#[$doc:meta])+ $name:ident;)*) => {$(
        $(#[$doc])+
        ///
        /// # Errors
        ///
        #[doc = concat!("Propagates errors from [`Interval::", stringify!($name), "`] on the")]
        /// outward-rounded input. The endpoints, center and radius must fit.
        pub fn $name(self) -> Result<Self, ConversionError> {
            Self::try_from_interval(self.try_interval()?.$name()?)
        }
    )*};
}

impl<T: IntervalEndpoint + DecimalMean + DecimalExpRound> Ball<T> {
    unary! {
        /// Enclose two raised to each value in the ball.
        ///
        /// ```
        /// use numkit::{Ball, Bid64};
        /// let x = Ball::new(Bid64::parse_exact("2")?, Bid64::ONE)?;
        /// let y = x.try_exp2()?;
        /// assert_eq!(y.into_parts(), (Bid64::parse_exact("5")?, Bid64::parse_exact("3")?));
        /// assert_eq!(y.try_log2()?, x);
        /// # Ok::<(), numkit::ConversionError>(())
        /// ```
        try_exp2;
        /// Enclose exp(x) − 1, avoiding subtraction of a rounded exponential.
        try_exp_m1;
        /// Enclose log₂(x) on a strictly positive input interval.
        try_log2;
        /// Enclose log₁₀(x) on a strictly positive input interval.
        try_log10;
        /// Enclose ln(1 + x) for an input interval strictly above −1.
        try_ln_1p;
    }
}

impl<T: IntervalEndpoint + DecimalMean + DecimalTrigRound> Ball<T> {
    unary! {
        /// Enclose the sine of every angle in radians, including interior extrema.
        try_sin;
        /// Enclose the cosine of every angle in radians, including interior extrema.
        try_cos;
        /// Enclose the tangent of every angle in radians. A pole anywhere
        /// in the input interval gives [`ConversionError::Invalid`].
        ///
        /// ```
        /// use numkit::{Ball, Bid64, ConversionError};
        /// let angles = Ball::new(Bid64::parse_exact("1.5")?, Bid64::parse_exact("0.5")?)?;
        /// assert!(angles.try_sin()?.contains(&Bid64::ONE));
        /// assert_eq!(angles.try_tan(), Err(ConversionError::Invalid));
        /// # Ok::<(), ConversionError>(())
        /// ```
        try_tan;
        /// Enclose the principal inverse sine in radians for inputs in `[-1, 1]`.
        try_asin;
        /// Enclose the principal inverse cosine in radians for inputs in `[-1, 1]`.
        try_acos;
        /// Enclose the principal inverse tangent in radians.
        try_atan;
    }

    /// Enclose the principal polar angles of all pairs `(x, self)` in radians.
    /// On the negative x-axis a singleton y retains its center's zero sign.
    /// If the outward y bounds reach both sides of the cut, the result
    /// covers both −π and π.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] if the outward rectangle includes
    /// the origin. Rejects overflow and undecidable endpoint rounding.
    pub fn try_atan2(self, x: Self) -> Result<Self, ConversionError> {
        // Directed subtraction and addition of a zero radius can turn
        // a single signed zero into [-0, +0], selecting both branches.
        let y = if self.is_singleton() {
            Interval::singleton(self.center)?
        } else {
            self.try_interval()?
        };
        Self::try_from_interval(y.try_atan2(x.try_interval()?)?)
    }
}

impl<T: IntervalEndpoint + DecimalMean + DecimalHyperbolicRound> Ball<T> {
    unary! {
        /// Enclose the hyperbolic sine.
        try_sinh;
        /// Enclose the hyperbolic cosine, including its minimum at zero.
        try_cosh;
        /// Enclose the hyperbolic tangent.
        try_tanh;
        /// Enclose the inverse hyperbolic sine.
        try_asinh;
        /// Enclose the inverse hyperbolic cosine for inputs at least one.
        try_acosh;
        /// Enclose the inverse hyperbolic tangent for inputs strictly between −1 and 1.
        try_atanh;
    }
}
