//! Shared forwarding implementations for floating-point arithmetic.
//! Decimal assignments can consume the previous coefficient. The interchange
//! types are Copy, so their primitive consumes two words.

use core::{
    iter::{Product, Sum},
    ops,
};

#[cfg(feature = "apb")]
use crate::binary::{Context as BinaryContext, Float};
use crate::{Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Rounding};
#[cfg(feature = "apd")]
use crate::{Context, Decimal};

/// Supplies mixed ownership, assignments and the remaining ownership form.
macro_rules! op {
    // Division needs a finite precision for repeating quotients.
    (@context $cx:ident, div) => { $cx::DEFAULT };
    (@context $cx:ident, $name:ident) => { $cx::UNLIMITED };
    (@big $ty:ident, $cx:ident, $trait:ident, $name:ident, $assign:ident, $method:ident) => {
        impl ops::$trait for &$ty {
            type Output = $ty;

            fn $name(self, rhs: Self) -> $ty {
                let mut ctx = op!(@context $cx, $name);
                ctx.$name(self, rhs)
            }
        }

        impl ops::$trait for $ty {
            type Output = Self;

            fn $name(self, rhs: Self) -> Self {
                ops::$trait::$name(&self, &rhs)
            }
        }

        op!(@forward $ty, $ty, $trait, $name, $assign, $method);
    };
    (@context div) => { Context::DEFAULT };
    (@context $name:ident) => { Context::UNLIMITED };
    (Decimal, $trait:ident, $name:ident, $assign:ident, $method:ident, $into:ident) => {
        op!(@decimal [#[cfg(has_allocator_api)] A: crate::DecimalAllocator,
                      #[cfg(has_allocator_api)] B: crate::DecimalAllocator]
                      allocated!(A, Decimal), allocated!(B, Decimal),
                      $trait, $name, $assign, $method, $into);
    };
    (@decimal [$($g:tt)*] $left:ty, $right:ty, $trait:ident, $name:ident,
              $assign:ident, $method:ident, $into:ident) => {
        impl<$($g)*> ops::$trait<&$right> for &$left {
            type Output = $left;

            fn $name(self, rhs: &$right) -> Self::Output {
                let mut ctx = op!(@context $name);
                #[cfg(has_allocator_api)]
                let mut out = Decimal::zero_in(self.allocator().clone());
                #[cfg(not(has_allocator_api))]
                let mut out = Decimal::ZERO;
                ctx.$into(&mut out, self, rhs);
                out
            }
        }

        impl<$($g)*> ops::$trait<$right> for $left {
            type Output = Self;

            fn $name(self, rhs: $right) -> Self {
                ops::$trait::$name(&self, &rhs)
            }
        }

        impl<$($g)*> ops::$trait<&$right> for $left {
            type Output = Self;

            fn $name(self, rhs: &$right) -> Self {
                ops::$trait::$name(&self, rhs)
            }
        }

        impl<$($g)*> ops::$trait<$right> for &$left {
            type Output = $left;

            fn $name(self, rhs: $right) -> Self::Output {
                ops::$trait::$name(self, &rhs)
            }
        }

        impl<$($g)*> ops::$assign<&$right> for $left {
            fn $method(&mut self, rhs: &$right) {
                crate::decimal::arithmetic::assign::$method(self, rhs);
            }
        }

        impl<$($g)*> ops::$assign<$right> for $left {
            fn $method(&mut self, rhs: $right) {
                self.$method(&rhs);
            }
        }
    };
    // Pass the right word in its own encoding. Converting it to the left
    // type first would pack a coefficient only to unpack it in the kernel.
    // For 123.45 × 2.50 (Dpd128 × Bid128), the median fell from 79.33 to
    // 38.53 ns. Division can hide the saving (Bid32 ÷ Dpd32, 40.43 vs
    // 40.56 ns). See crates/comparison/mixed.md, 16 pairs on an AMD EPYC 9V74.
    ($ty:ident, $rhs:ident, $trait:ident, $name:ident, $assign:ident, $method:ident, $round:ident) => {
        impl ops::$trait<$rhs> for $ty {
            type Output = Self;

            fn $name(self, rhs: $rhs) -> Self {
                self.$round(rhs, Rounding::HalfEven).0
            }
        }

        impl ops::$trait<&$rhs> for &$ty {
            type Output = $ty;

            fn $name(self, rhs: &$rhs) -> $ty {
                ops::$trait::$name(*self, *rhs)
            }
        }

        op!(@forward $ty, $rhs, $trait, $name, $assign, $method);
    };
    (@forward $ty:ident, $rhs:ident, $trait:ident, $name:ident, $assign:ident, $method:ident) => {
        impl ops::$trait<&$rhs> for $ty {
            type Output = Self;

            fn $name(self, rhs: &$rhs) -> Self {
                ops::$trait::$name(&self, rhs)
            }
        }

        impl ops::$trait<$rhs> for &$ty {
            type Output = $ty;

            fn $name(self, rhs: $rhs) -> $ty {
                ops::$trait::$name(self, &rhs)
            }
        }

        impl ops::$assign<&$rhs> for $ty {
            fn $method(&mut self, rhs: &$rhs) {
                *self = ops::$trait::$name(&*self, rhs)
            }
        }

        impl ops::$assign<$rhs> for $ty {
            fn $method(&mut self, rhs: $rhs) {
                self.$method(&rhs)
            }
        }
    };
}

/// Reduce left to right. Starting with the first operand preserves
/// its quantum and avoids rounding a single arbitrary-precision input.
macro_rules! arithmetic {
    ($ty:ident $(, $rhs:ident, $same:ident)?) => {
        arithmetic!(@ops $ty $(, $rhs, $same)?);

        impl Sum for $ty {
            fn sum<I: Iterator<Item = Self>>(iter: I) -> Self {
                arithmetic!(@sum $ty, iter)
            }
        }

        impl Product for $ty {
            fn product<I: Iterator<Item = Self>>(iter: I) -> Self {
                iter.reduce(ops::Mul::mul).unwrap_or(Self::ONE)
            }
        }

        impl<'a> Sum<&'a $ty> for $ty {
            fn sum<I: Iterator<Item = &'a $ty>>(iter: I) -> Self {
                arithmetic!(@sum_ref $ty, iter)
            }
        }

        impl<'a> Product<&'a $ty> for $ty {
            fn product<I: Iterator<Item = &'a $ty>>(mut iter: I) -> Self {
                match iter.next() {
                    Some(first) => iter.fold(first.clone(), ops::Mul::mul),
                    None => Self::ONE,
                }
            }
        }
    };
    (@sum Decimal, $iter:ident) => { crate::reduction::sum($iter) };
    (@sum_ref Decimal, $iter:ident) => { crate::reduction::sum($iter) };
    (@sum_ref Float, $iter:ident) => {
        $iter.cloned().reduce(ops::Add::add).unwrap_or(Self::ZERO)
    };
    (@sum $ty:ident, $iter:ident) => { $iter.reduce(ops::Add::add).unwrap_or(Self::ZERO) };
    (@sum_ref $ty:ident, $iter:ident) => {
        $iter.copied().reduce(ops::Add::add).unwrap_or(Self::ZERO)
    };
    (@ops Float) => { arithmetic!(@big Float, BinaryContext); };
    (@big $ty:ident, $cx:ident) => {
        op!(@big $ty, $cx, Add, add, AddAssign, add_assign);
        op!(@big $ty, $cx, Sub, sub, SubAssign, sub_assign);
        op!(@big $ty, $cx, Mul, mul, MulAssign, mul_assign);
        op!(@big $ty, $cx, Div, div, DivAssign, div_assign);
        op!(@big $ty, $cx, Rem, rem, RemAssign, rem_assign);
    };
    (@ops Decimal) => {
        op!(Decimal, Add, add, AddAssign, add_assign, add_into);
        op!(Decimal, Sub, sub, SubAssign, sub_assign, sub_into);
        op!(Decimal, Mul, mul, MulAssign, mul_assign, mul_into);
        op!(Decimal, Div, div, DivAssign, div_assign, div_into);
        op!(Decimal, Rem, rem, RemAssign, rem_assign, rem_into);
    };
    (@ops $ty:ident, $other:ident, $same:ident) => {
        arithmetic!(@pair $ty, $ty, $same);
        arithmetic!(@pair $ty, $other, general);
    };
    (@pair $ty:ident, $rhs:ident, bid) => {
        arithmetic!(@methods $ty, $rhs, add_impl, sub_impl, mul_impl, div_impl);
    };
    (@pair $ty:ident, $rhs:ident, general) => {
        arithmetic!(@methods $ty, $rhs, add_round, sub_round, mul_round, div_round);
    };
    (@methods $ty:ident, $rhs:ident, $add:ident, $sub:ident, $mul:ident, $div:ident) => {
        op!($ty, $rhs, Add, add, AddAssign, add_assign, $add);
        op!($ty, $rhs, Sub, sub, SubAssign, sub_assign, $sub);
        op!($ty, $rhs, Mul, mul, MulAssign, mul_assign, $mul);
        op!($ty, $rhs, Div, div, DivAssign, div_assign, $div);
        op!($ty, $rhs, Rem, rem, RemAssign, rem_assign, rem_round);
    };
}

#[cfg(feature = "apd")]
arithmetic!(Decimal);
#[cfg(feature = "apb")]
arithmetic!(Float);
arithmetic!(Bid32, Dpd32, bid);
arithmetic!(Bid64, Dpd64, bid);
arithmetic!(Bid96, Dpd96, bid);
arithmetic!(Bid128, Dpd128, bid);
arithmetic!(Bid256, Dpd256, bid);
arithmetic!(Dpd32, Bid32, general);
arithmetic!(Dpd64, Bid64, general);
arithmetic!(Dpd96, Bid96, general);
arithmetic!(Dpd128, Bid128, general);
arithmetic!(Dpd256, Bid256, general);
