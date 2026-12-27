//! Choose the result format independently of the two source formats.
//! Both inputs arrive as exact fields. Only the result is rounded.

use crate::{
    Bid32, Bid64, Bid96, Bid128, Bid256, ConstOperand, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Kind,
    Rounding, Status,
    bounded::{Value, product_256},
};

/// Binary arithmetic on a pair of finite fields.
#[derive(Clone, Copy)]
enum Op {
    /// Arithmetic sum.
    Add,
    /// Difference, with the second sign flipped only for finite operands.
    Sub,
    /// Exact coefficient product.
    Mul,
}

impl Op {
    /// Each input coefficient fits in 256 bits. The sum kernel keeps
    /// 81 leading places and the sign of the discarded part. All target
    /// formats have fewer digits. The product fits in eight limbs.
    const fn finite(self, a: Value, mut b: Value, mode: Rounding) -> Value {
        match self {
            Self::Mul => Value::new(a.neg != b.neg, product_256(a.m, b.m), a.e + b.e),
            Self::Add | Self::Sub => {
                b.neg ^= matches!(self, Self::Sub);
                a.sum(b, matches!(mode, Rounding::Floor))
            }
        }
    }
}

/// Use each destination's finalizer and special arithmetic. A finite
/// operand paired with a special only contributes its sign and zero
/// classification. Converting its magnitude could spuriously overflow.
macro_rules! destination {
    ($($t:ty),+) => {$(
        impl $t {
            /// Take the square root of any bounded operand and round once
            /// to this format. Use `const_operand()` on the input.
            /// Signed zero keeps its sign. Negative nonzero inputs signal
            /// [`Status::INVALID_OPERATION`].
            pub const fn const_sqrt_from(a: ConstOperand, mode: Rounding) -> (Self, Status) {
                if matches!(a.0.kind, Kind::Finite) {
                    let v = a.0.wide();
                    if !v.neg || v.exact_zero() {
                        // Keep the integer root's guard digit and remainder
                        // until the destination also applies its exponent limits.
                        return Self::reduction_round(v.sqrt(Self::DIGITS as i64), mode);
                    }
                }
                Self::special_source(a).sqrt_round(mode)
            }

            /// Add any two bounded operands, rounding once to this format.
            /// Take both inputs with their `const_operand()` methods.
            pub const fn const_add_from(a: ConstOperand, b: ConstOperand, mode: Rounding) -> (Self, Status) {
                Self::binary_from(a, b, Op::Add, mode)
            }

            /// Subtract any two bounded operands, rounding once to this format.
            /// Take both inputs with their `const_operand()` methods.
            pub const fn const_sub_from(a: ConstOperand, b: ConstOperand, mode: Rounding) -> (Self, Status) {
                Self::binary_from(a, b, Op::Sub, mode)
            }

            /// Multiply any two bounded operands, rounding once to this format.
            /// Take both inputs with their `const_operand()` methods.
            pub const fn const_mul_from(a: ConstOperand, b: ConstOperand, mode: Rounding) -> (Self, Status) {
                Self::binary_from(a, b, Op::Mul, mode)
            }

            /// Pick the finite kernel before making any destination values.
            const fn binary_from(a: ConstOperand, b: ConstOperand, op: Op, mode: Rounding) -> (Self, Status) {
                if matches!(a.0.kind, Kind::Finite) && matches!(b.0.kind, Kind::Finite) {
                    return Self::reduction_round(op.finite(a.0.wide(), b.0.wide(), mode), mode);
                }
                let x = Self::special_source(a);
                let y = Self::special_source(b);
                match op {
                    Op::Add => x.const_add_round(y, mode),
                    Op::Sub => x.const_sub_round(y, mode),
                    Op::Mul => x.const_mul_round(y, mode),
                }
            }

            /// Keep nonfinite classifications and the low diagnostic digits.
            const fn special_source(x: ConstOperand) -> Self {
                if matches!(x.0.kind, Kind::Finite) {
                    let magnitude = if x.0.wide().exact_zero() { Self::ZERO } else { Self::ONE };
                    magnitude.with_sign(x.0.neg)
                } else {
                    Self::const_from_with_status(x, Rounding::HalfEven).0
                }
            }
        }
    )+};
}

destination!(
    Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
);
