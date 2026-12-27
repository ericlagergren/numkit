//! Const-checked rational literals, including 256-bit components.

use super::{Parts, Rational32, Rational64, Rational128, Rational256, Wide};

/// Construct a reduced rational from two decimal integer literals.
///
/// Give a signed numerator and positive denominator in the constructor's
/// range. For `Rational` (feature `alloc`) these are `i128` and `u128`.
/// Use `Rational::from_ratio` at runtime for larger components.
///
/// ```
/// use numkit::{rat, Rational64};
/// const RATE: Rational64 = rat!(-2 / 3 as Rational64);
/// assert_eq!(RATE, rat!(-10 / 15 as Rational64));
/// ```
///
/// The denominator must be positive.
///
/// ```compile_fail
/// use numkit::{rat, Rational64};
/// let x = rat!(1 / 0 as Rational64);
/// ```
///
/// Both components must fit before reduction.
///
/// ```compile_fail
/// use numkit::{rat, Rational32};
/// let x = rat!(2147483648 / 1 as Rational32);
/// ```
///
/// ```compile_fail
/// use numkit::{rat, Rational32};
/// let x = rat!(1 / 4294967296 as Rational32);
/// ```
#[macro_export]
macro_rules! rat {
    (- $n:literal / $d:literal as $ty:ty) => {
        const { <$ty>::__rat(true, ::core::stringify!($n), ::core::stringify!($d)) }
    };
    ($n:literal / $d:literal as $ty:ty) => {
        const { <$ty>::__rat(false, ::core::stringify!($n), ::core::stringify!($d)) }
    };
}

/// Decode unsigned magnitudes without first fitting them into a Rust primitive.
#[expect(
    clippy::panic,
    reason = "compile-time diagnostics for invalid literals"
)]
const fn components(neg: bool, n: &str, d: &str) -> Parts {
    let (Ok(n), Ok(d)) = (Wide::from_str_radix(n, 10), Wide::from_str_radix(d, 10)) else {
        panic!("expected decimal integer literals")
    };
    if d.bit_len() == 0 {
        panic!("rational literal has a zero denominator")
    }
    Parts { neg, n, d }
}

/// Check each input using the same width limits as ordinary conversions.
macro_rules! literal {
    ($($ty:ident),+) => {$(
        impl $ty {
            #[doc(hidden)]
            pub const fn __rat(neg: bool, n: &str, d: &str) -> Self {
                let Ok(x) = Self::fit(components(neg, n, d)) else {
                    panic!("rational literal is out of range for this type")
                };
                match Self::new(x.n, x.d) {
                    Ok(value) => value,
                    Err(_) => panic!("invalid rational literal"),
                }
            }
        }
    )+};
}

literal!(Rational32, Rational64, Rational128, Rational256);

#[cfg(feature = "alloc")]
impl super::Rational {
    #[doc(hidden)]
    pub const fn __rat(neg: bool, n: &str, d: &str) -> Self {
        let x = Rational128::__rat(neg, n, d).parts();
        Self::inline(x.neg, super::four(x.n), super::four(x.d))
    }
}
