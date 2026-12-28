//! Exact products, then a single destination check or approximation.
//!
//! Each bounded product has numerator magnitude at most 2^510 and
//! denominator below 2^512. Cross multiplication gives terms strictly
//! below 2^1022. Their sum is below 2^1023, and the product of the two
//! denominators is below 2^1024. Division by a third bounded component
//! only requires three factors. No signed negation or carry is lost.

mod sum;
use core::cmp::Ordering;

use ruint::aliases::U1024;
pub use sum::BoundedRationalSum;

use super::{Parts, RationalContext, Wide, approx};
use crate::{ConversionError, Status};

/// A signed expression before reduction. Zero denominator denotes division by zero.
struct Expression {
    /// Sign before normalizing zero.
    neg: bool,
    /// Numerator magnitude.
    n: U1024,
    /// Denominator.
    d: U1024,
}

/// Exact multiplication of two magnitudes of up to 512 bits.
const fn product(a: Wide, b: Wide) -> U1024 {
    a.widening_mul(b)
}

impl Expression {
    /// Add two complete products, or subtract the second.
    fn sum(a: Parts, b: Parts, sub: bool) -> Self {
        let x = product(a.n, b.d);
        let y = product(b.n, a.d);
        let (neg, n) = if a.neg == (b.neg ^ sub) {
            (a.neg, x + y)
        } else if y > x {
            (!a.neg, y - x)
        } else {
            (a.neg, x - y)
        };
        Self {
            neg,
            n,
            d: product(a.d, b.d),
        }
    }

    /// Divide the completed product by an original input.
    const fn quotient(a: Parts, b: Parts) -> Self {
        Self {
            neg: a.neg ^ b.neg,
            n: product(a.n, b.d),
            d: product(a.d, b.n),
        }
    }

    /// A comparison needs neither a common denominator nor a reduction.
    fn compare(a: Parts, b: Parts) -> Ordering {
        let left = a.neg && a.n != Wide::ZERO;
        let right = b.neg && b.n != Wide::ZERO;
        if left != right {
            return right.cmp(&left);
        }
        let order = product(a.n, b.d).cmp(&product(b.n, a.d));
        if left { order.reverse() } else { order }
    }

    /// Reduce before testing the destination. Approximations use the
    /// same signed storage limits and neighbor selection as ordinary arithmetic.
    fn finish(
        self,
        policy: Option<(RationalContext, u32)>,
    ) -> Result<(Parts, Status), ConversionError> {
        if self.d == U1024::ZERO {
            return Err(ConversionError::DivisionByZero);
        }
        let g = self.n.gcd(self.d);
        let (mut n, mut d) = (self.n / g, self.d / g);
        let mut flags = Status::EMPTY;
        if let Some((cx, bits)) = policy {
            let (p, q, mode) = cx.limits(self.neg, bits);
            let (p, q) = (U1024::from(p), U1024::from(q));
            if n > p || d > q {
                (n, d) = approx::fused_bounded(n, d, p, q, self.neg, mode)?;
                flags = RationalContext::CHANGED;
            }
        }
        let n = Wide::checked_from_limbs_slice(n.as_limbs()).ok_or(ConversionError::Range)?;
        let d = Wide::checked_from_limbs_slice(d.as_limbs()).ok_or(ConversionError::Range)?;
        Ok((
            Parts {
                neg: self.neg && n != Wide::ZERO,
                n,
                d,
            },
            flags,
        ))
    }
}

/// Use the same expression for checked and budgeted arithmetic.
macro_rules! operation {
    ($bits:expr, $checked:ident, $rounded:ident, $description:literal, |$x:ident, $($arg:ident),+| $expr:expr $(, $zero:literal)?) => {
        #[doc = $description]
        /// Reduce the complete result before checking the destination.
        ///
        /// # Errors
        ///
        /// Returns [`ConversionError::Range`] if the reduced result does not fit.
        $(#[doc = $zero])?
        pub fn $checked(self, $($arg: Self),+) -> Result<Self, ConversionError> {
            let $x = self;
            Self::fit(($expr).finish(None)?.0)
        }

        #[doc = $description]
        /// Apply the budget once, after exact evaluation.
        ///
        /// # Errors
        ///
        /// Returns [`ConversionError::Range`] for an impossible direction.
        $(#[doc = $zero])?
        pub fn $rounded(self, $($arg: Self,)+ cx: RationalContext) -> Result<(Self, Status), ConversionError> {
            let $x = self;
            let (p, flags) = ($expr).finish(Some((cx, $bits)))?;
            Ok((Self::fit(p)?, flags))
        }
    };
}

/// All bounded widths can evaluate two products in the same workspace.
macro_rules! bounded {
    ($ty:ty,$bits:literal) => {
        impl $ty {
            operation!(
                $bits,
                checked_mul_add,
                mul_add_round,
                "Compute `self * b + c`.",
                |a, b, c| Expression::sum(a.product_parts(b, false), c.parts(), false)
            );
            operation!(
                $bits,
                checked_mul_sub,
                mul_sub_round,
                "Compute `self * b - c`.",
                |a, b, c| Expression::sum(a.product_parts(b, false), c.parts(), true)
            );
            operation!(
                $bits,
                checked_mul_div,
                mul_div_round,
                "Compute `self * b / c`.",
                |a, b, c| Expression::quotient(a.product_parts(b, false), c.parts()),
                "Returns [`ConversionError::DivisionByZero`] if `c` is zero."
            );
            operation!(
                $bits,
                checked_mul_add_mul,
                mul_add_mul_round,
                "Compute `self * b + c * d`.",
                |a, b, c, d| Expression::sum(
                    a.product_parts(b, false),
                    c.product_parts(d, false),
                    false
                )
            );
            operation!(
                $bits,
                checked_mul_sub_mul,
                mul_sub_mul_round,
                "Compute `self * b - c * d`.",
                |a, b, c, d| Expression::sum(
                    a.product_parts(b, false),
                    c.product_parts(d, false),
                    true
                )
            );

            /// Compare `self * b` with `c * d` without storing either product in the destination.
            pub fn cmp_products(self, b: Self, c: Self, d: Self) -> Ordering {
                Expression::compare(self.product_parts(b, false), c.product_parts(d, false))
            }
        }
    };
}
bounded!(super::Rational32, 32);
bounded!(super::Rational64, 64);
bounded!(super::Rational128, 128);
bounded!(super::Rational256, 256);

#[cfg(feature = "alloc")]
use super::Rational;

#[cfg(feature = "alloc")]
impl Rational {
    /// Compute `self * b + c` exactly.
    pub fn mul_add(&self, b: &Self, c: &Self) -> Self {
        self * b + c
    }
    /// Compute `self * b - c` exactly.
    pub fn mul_sub(&self, b: &Self, c: &Self) -> Self {
        self * b - c
    }
    /// Compute `self * b / c` exactly.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::DivisionByZero`] for zero `c`.
    pub fn checked_mul_div(&self, b: &Self, c: &Self) -> Result<Self, ConversionError> {
        (self * b).checked_div(c)
    }
    /// Compute `self * b + c * d` exactly.
    pub fn mul_add_mul(&self, b: &Self, c: &Self, d: &Self) -> Self {
        self * b + c * d
    }
    /// Compute `self * b - c * d` exactly.
    pub fn mul_sub_mul(&self, b: &Self, c: &Self, d: &Self) -> Self {
        self * b - c * d
    }
    /// Compare `self * b` with `c * d` exactly.
    pub fn cmp_products(&self, b: &Self, c: &Self, d: &Self) -> Ordering {
        (self * b).cmp(&(c * d))
    }
}

#[cfg(feature = "alloc")]
impl RationalContext {
    /// Compute `a * b + c` exactly, then apply the budget once.
    ///
    /// # Errors
    ///
    /// Rejects an impossible direction.
    pub fn mul_add(
        self,
        a: &Rational,
        b: &Rational,
        c: &Rational,
    ) -> Result<(Rational, Status), ConversionError> {
        self.round(&a.mul_add(b, c))
    }
    /// Compute `a * b - c` exactly, then apply the budget once.
    ///
    /// # Errors
    ///
    /// Rejects an impossible direction.
    pub fn mul_sub(
        self,
        a: &Rational,
        b: &Rational,
        c: &Rational,
    ) -> Result<(Rational, Status), ConversionError> {
        self.round(&a.mul_sub(b, c))
    }
    /// Compute `a * b / c` exactly, then apply the budget once.
    ///
    /// # Errors
    ///
    /// Rejects division by zero and impossible directions.
    pub fn mul_div(
        self,
        a: &Rational,
        b: &Rational,
        c: &Rational,
    ) -> Result<(Rational, Status), ConversionError> {
        self.round(&a.checked_mul_div(b, c)?)
    }
    /// Compute `a * b + c * d` exactly, then apply the budget once.
    ///
    /// # Errors
    ///
    /// Rejects an impossible direction.
    pub fn mul_add_mul(
        self,
        a: &Rational,
        b: &Rational,
        c: &Rational,
        d: &Rational,
    ) -> Result<(Rational, Status), ConversionError> {
        self.round(&a.mul_add_mul(b, c, d))
    }
    /// Compute `a * b - c * d` exactly, then apply the budget once.
    ///
    /// # Errors
    ///
    /// Rejects an impossible direction.
    pub fn mul_sub_mul(
        self,
        a: &Rational,
        b: &Rational,
        c: &Rational,
        d: &Rational,
    ) -> Result<(Rational, Status), ConversionError> {
        self.round(&a.mul_sub_mul(b, c, d))
    }
}
