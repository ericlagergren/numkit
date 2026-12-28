//! Nearest decimal constants at the destination precision. Parse the exact
//! rounded literals at compile time, without a binary floating-point step.

/// BID and DPD of the same width share the rounded decimal literals.
/// Supply all three provided methods too. Computing them from the other
/// rounded constants can change their last digit.
macro_rules! constants {
    ($bid:ident, $dpd:ident; $($values:tt)+) => {
        constants!($bid; $($values)+);
        constants!($dpd; $($values)+);
    };
    ($t:ident; $($name:ident = $value:literal,)+) => {
        impl ::num_traits::FloatConst for crate::$t {
            $(
                fn $name() -> Self {
                    crate::dec!($value as Self)
                }
            )+
        }
    };
}

mod values;
