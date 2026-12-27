//! Choose the result format independently of the source formats.
//! Inputs arrive as exact fields. Only the result is rounded.

use super::Fields;
use crate::{
    Bid32, Bid64, Bid96, Bid128, Bid256, ConstOperand, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Kind,
    Rounding, Status, bounded::Value, fixed::fused_sum,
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
    const fn finite(self, a: Fields, mut b: Fields, mode: Rounding) -> Value {
        match self {
            Self::Mul => a.product(b),
            Self::Add | Self::Sub => {
                b.neg ^= matches!(self, Self::Sub);
                a.wide().sum(b.wide(), matches!(mode, Rounding::Floor))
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

            /// Compute a × b + c from any three bounded operands, rounding
            /// once to this format. Use `const_operand()` on each input.
            /// The product can exceed the destination range before addition.
            pub const fn const_mul_add_from(
                a: ConstOperand,
                b: ConstOperand,
                c: ConstOperand,
                mode: Rounding,
            ) -> (Self, Status) {
                if matches!((a.0.kind, b.0.kind, c.0.kind), (Kind::Finite, Kind::Finite, Kind::Finite)) {
                    // Fixed256 products can have 154 digits. A narrow
                    // alignment window could lose digits before cancellation.
                    let p = a.0.product(b.0);
                    let sum = fused_sum(p, c.0.wide(), matches!(mode, Rounding::Floor));
                    return Self::reduction_round(sum, mode);
                }
                Self::special_source(a).const_mul_add_round(
                    Self::special_source(b), Self::special_source(c), mode,
                )
            }

            /// Pick the finite kernel before making any destination values.
            const fn binary_from(a: ConstOperand, b: ConstOperand, op: Op, mode: Rounding) -> (Self, Status) {
                if matches!(a.0.kind, Kind::Finite) && matches!(b.0.kind, Kind::Finite) {
                    return Self::reduction_round(op.finite(a.0, b.0, mode), mode);
                }
                let x = Self::special_source(a);
                let y = Self::special_source(b);
                match op {
                    Op::Add => x.const_add_round(y, mode),
                    Op::Sub => x.const_sub_round(y, mode),
                    Op::Mul => x.const_mul_round(y, mode),
                }
            }

            /// Divide any two bounded operands, rounding once to this format.
            /// Take both inputs with their `const_operand()` methods.
            /// An exact quotient retains trailing zeros up to the difference
            /// of the input exponents, subject to the destination limits.
            pub const fn const_div_from(
                a: ConstOperand,
                b: ConstOperand,
                mode: Rounding,
            ) -> (Self, Status) {
                if matches!((a.0.kind, b.0.kind), (Kind::Finite, Kind::Finite))
                    && b.0.coeff.bit_len() != 0
                {
                    // Keep the remainder through the destination's precision
                    // and subnormal cut, even for very different input scales.
                    let q = Value::guarded_quotient(a.0.wide(), b.0.wide(), Self::DIGITS as i64);
                    return Self::reduction_round(q, mode);
                }
                Self::special_source(a).const_div_round(Self::special_source(b), mode)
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

            /// Compute a × b + c × d, rounding once to this format.
            /// Take all four bounded inputs with their `const_operand()` methods.
            pub const fn const_mul_add_mul_from(
                a: ConstOperand,
                b: ConstOperand,
                c: ConstOperand,
                d: ConstOperand,
                mode: Rounding,
            ) -> (Self, Status) {
                Self::products_from([a, b, c, d], false, mode)
            }

            /// Compute a × b − c × d, rounding once to this format.
            /// Take all four bounded inputs with their `const_operand()` methods.
            pub const fn const_mul_sub_mul_from(
                a: ConstOperand,
                b: ConstOperand,
                c: ConstOperand,
                d: ConstOperand,
                mode: Rounding,
            ) -> (Self, Status) {
                Self::products_from([a, b, c, d], true, mode)
            }

            /// Form both exact products before alignment. Only finite operands
            /// participate in sign reversal, preserving diagnostic signs.
            const fn products_from(
                [a, b, c, d]: [ConstOperand; 4],
                subtract: bool,
                mode: Rounding,
            ) -> (Self, Status) {
                if matches!(
                    (a.0.kind, b.0.kind, c.0.kind, d.0.kind),
                    (Kind::Finite, Kind::Finite, Kind::Finite, Kind::Finite)
                ) {
                    let p = a.0.product(b.0);
                    let mut q = c.0.product(d.0);
                    q.neg ^= subtract;
                    // Both magnitudes have at most 154 digits. The 157-place
                    // window preserves cancellation and the signed remainder.
                    let sum = crate::fixed::fused_sum(p, q, matches!(mode, Rounding::Floor));
                    return Self::reduction_round(sum, mode);
                }
                let (a, b) = (Self::special_source(a), Self::special_source(b));
                let (c, d) = (Self::special_source(c), Self::special_source(d));
                if subtract {
                    a.const_mul_sub_mul_round(b, c, d, mode)
                } else {
                    a.const_mul_add_mul_round(b, c, d, mode)
                }
            }
        }
    )+};
}

destination!(
    Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
);
