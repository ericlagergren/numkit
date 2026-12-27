//! Generate both components through the scalar strategies. Apply the same
//! mapping after each shrink so an enclosure never leaves its domain.

#[cfg(feature = "arbitrary")]
use ::arbitrary::{
    Arbitrary, Error, MaxRecursionReached, Unstructured, size_hint::try_recursion_guard,
};
#[cfg(feature = "proptest")]
use ::proptest::{
    arbitrary::{Arbitrary as Property, ParamsFor, StrategyFor, any_with},
    strategy::{FilterMap, Strategy},
};

use crate::{Ball, Complex, DecimalArithmetic, DecimalConvert, Dual, Interval};

/// A nonfinite endpoint becomes the scalar default (zero for numkit).
fn finite<T: DecimalArithmetic + Default>(value: T) -> T {
    if value.is_finite() {
        value
    } else {
        T::default()
    }
}

/// Keep both sampled quanta, including equal endpoints with distinct signs.
fn interval<T: DecimalArithmetic + DecimalConvert + Default>(
    (a, b): (T, T),
) -> Option<Interval<T>> {
    let (a, b) = (finite(a), finite(b));
    if b < a {
        Interval::new(b, a)
    } else {
        Interval::new(a, b)
    }
    .ok()
}

/// A minimum signed fixed coefficient has no positive counterpart. Its
/// fallback radius, like a nonfinite input, produces a singleton ball.
fn ball<T: DecimalArithmetic + Default>((center, radius): (T, T)) -> Option<Ball<T>> {
    let radius = finite(radius).try_abs().unwrap_or_default();
    Ball::new(finite(center), radius).ok()
}

/// The tuple owns the input order, generation parameters and size hints.
/// Keep the checked constructors as the final authority on valid bounds.
macro_rules! components {
    ($ty:ident $(, $bound:ident)*; $build:expr) => {
        #[cfg(feature = "arbitrary")]
        impl<'a, T: Arbitrary<'a> $(+ $bound)*> Arbitrary<'a> for $ty<T> {
            fn arbitrary(input: &mut Unstructured<'a>) -> Result<Self, Error> {
                $build(<(T, T)>::arbitrary(input)?).ok_or(Error::IncorrectFormat)
            }

            fn arbitrary_take_rest(input: Unstructured<'a>) -> Result<Self, Error> {
                $build(<(T, T)>::arbitrary_take_rest(input)?).ok_or(Error::IncorrectFormat)
            }

            fn size_hint(depth: usize) -> (usize, Option<usize>) {
                Self::try_size_hint(depth).unwrap_or_default()
            }

            fn try_size_hint(depth: usize) -> Result<(usize, Option<usize>), MaxRecursionReached> {
                try_recursion_guard(depth, <(T, T)>::try_size_hint)
            }
        }

        #[cfg(feature = "proptest")]
        impl<T: Property $(+ $bound)*> Property for $ty<T> {
            type Parameters = ParamsFor<(T, T)>;
            type Strategy = FilterMap<StrategyFor<(T, T)>, fn((T, T)) -> Option<Self>>;

            fn arbitrary_with(params: Self::Parameters) -> Self::Strategy {
                any_with::<(T, T)>(params).prop_filter_map("valid components", $build)
            }
        }
    };
}

components!(Complex; |(a, b)| Some(Complex::new(a, b)));
components!(Dual; |(a, b)| Some(Dual::new(a, b)));
components!(Interval, DecimalArithmetic, DecimalConvert, Default; interval);
components!(Ball, DecimalArithmetic, Default; ball);
