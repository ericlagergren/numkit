//! IEEE 754-2019 minimum and maximum operations, distinct from GDA min and max.
use core::cmp::Ordering;

use super::Fields;
use crate::{
    Bid32, Bid64, Bid96, Bid128, Bid256, DecimalInterchange, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
    InterchangeContext, Kind, Status,
};

/// Which extremum to return and how to handle an unordered comparison.
struct Selection {
    /// Choose the larger operand.
    maximum: bool,
    /// Compare absolute values first, breaking ties by signed value.
    magnitude: bool,
    /// Ignore a single NaN even when signaling.
    number: bool,
}

impl Selection {
    /// Numerical ties use the decimal total order. This puts −0 below +0
    /// and orders equal values of the same sign by their quantum.
    const fn numeric(&self, x: Fields, y: Fields) -> Fields {
        let order = if self.magnitude || x.neg == y.neg {
            x.magnitude(y)
        } else {
            Ordering::Equal
        };
        let greater = if order.is_eq() {
            if x.neg != y.neg {
                !x.neg
            } else {
                (x.exp > y.exp) != x.neg
            }
        } else {
            order.is_gt() != (!self.magnitude && x.neg)
        };
        if greater == self.maximum { x } else { y }
    }

    /// Quiet the first signaling NaN, falling back to the first quiet
    /// NaN, unless a Number operation has exactly one numeric operand.
    const fn select(&self, x: Fields, y: Fields, emin: i64) -> (Fields, Status) {
        let a = matches!(x.kind, Kind::Quiet | Kind::Signaling);
        let b = matches!(y.kind, Kind::Quiet | Kind::Signaling);
        let mut flags = if matches!(x.kind, Kind::Signaling) || matches!(y.kind, Kind::Signaling) {
            Status::INVALID_OPERATION
        } else {
            Status::EMPTY
        };
        let result = if !a && !b {
            self.numeric(x, y)
        } else if self.number && a != b {
            if a { y } else { x }
        } else {
            let mut nan =
                if matches!(x.kind, Kind::Signaling) || (a && !matches!(y.kind, Kind::Signaling)) {
                    x
                } else {
                    y
                };
            nan.kind = Kind::Quiet;
            nan
        };
        if matches!(result.kind, Kind::Finite)
            && !result.wide().exact_zero()
            && result.wide().adjusted() < emin
        {
            flags.0 |= Status::SUBNORMAL.0;
        }
        (result, flags)
    }
}

/// Describe the eight choices once for the concrete words and their context.
macro_rules! operations {
    ($method:ident) => {
        $method!(
            minimum,
            minimum_with_status,
            false,
            false,
            false,
            "Smaller value, propagating NaNs."
        );
        $method!(
            maximum,
            maximum_with_status,
            true,
            false,
            false,
            "Larger value, propagating NaNs."
        );
        $method!(
            minimum_number,
            minimum_number_with_status,
            false,
            false,
            true,
            "Smaller value, ignoring one quiet or signaling NaN."
        );
        $method!(
            maximum_number,
            maximum_number_with_status,
            true,
            false,
            true,
            "Larger value, ignoring one quiet or signaling NaN."
        );
        $method!(
            minimum_magnitude,
            minimum_magnitude_with_status,
            false,
            true,
            false,
            "Smaller magnitude, breaking ties by minimum and propagating NaNs."
        );
        $method!(
            maximum_magnitude,
            maximum_magnitude_with_status,
            true,
            true,
            false,
            "Larger magnitude, breaking ties by maximum and propagating NaNs."
        );
        $method!(
            minimum_magnitude_number,
            minimum_magnitude_number_with_status,
            false,
            true,
            true,
            "Smaller magnitude, breaking ties by minimum and ignoring one NaN."
        );
        $method!(
            maximum_magnitude_number,
            maximum_magnitude_number_with_status,
            true,
            true,
            true,
            "Larger magnitude, breaking ties by maximum and ignoring one NaN."
        );
    };
}

/// The stateless methods are usable in constant expressions.
macro_rules! word {
    ($name:ident,$flags:ident,$max:literal,$mag:literal,$number:literal,$doc:literal) => {
        #[doc=$doc]
        ///
        /// Orders −0 below +0 and returns a canonical encoding.
        #[doc=concat!("Use [Self::",stringify!($flags),"] to inspect conditions.")]
        pub const fn $name(self, rhs: Self) -> Self {
            self.$flags(rhs).0
        }

        #[doc=$doc]
        ///
        /// Orders −0 below +0. Reports invalid operation for any signaling
        /// NaN and subnormal for a selected subnormal. A propagated NaN is
        /// quieted, preferring the first signaling operand.
        pub const fn $flags(self, rhs: Self) -> (Self, Status) {
            let mode = Selection {
                maximum: $max,
                magnitude: $mag,
                number: $number,
            };
            Self::math_result(mode.select(
                self.fields().math_word(),
                rhs.fields().math_word(),
                Self::EMIN,
            ))
        }
    };
}

/// The context records conditions even when a numeric operand is selected.
macro_rules! context {
    ($name:ident,$flags:ident,$max:literal,$mag:literal,$number:literal,$doc:literal) => {
        #[doc=$doc]
        ///
        /// Orders −0 below +0. Any signaling NaN raises invalid operation,
        /// even if the result is numeric. Selected subnormals raise subnormal.
        pub fn $name<T: DecimalInterchange>(&mut self, x: T, y: T) -> T {
            let mode = Selection {
                maximum: $max,
                magnitude: $mag,
                number: $number,
            };
            let (value, flags) = mode.select(x.unpack(), y.unpack(), T::EMIN);
            self.raise(flags);
            T::pack(value)
        }
    };
}

/// Include all interchange encodings and widths.
macro_rules! words {
    ($($ty:ident),+) => {$(
        impl $ty {
            operations!(word);
        }
    )+};
}
words!(
    Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
);

impl InterchangeContext {
    operations!(context);
}
