//! Product division with no intermediate rounding or exponent check.

use super::{Fields, kernel::Layout};
use crate::{Kind, Rounding, Status, bounded::Value};

/// A finite zero, of either sign.
fn zero(x: Fields) -> bool {
    x.kind == Kind::Finite && x.coeff.is_zero()
}

/// Only the final quotient is constrained by the destination layout.
pub(super) fn quotient<T: Layout<N>, const N: usize>(
    x: Fields,
    y: Fields,
    d: Fields,
    mode: Rounding,
) -> (Fields, Status) {
    let invalid = (
        Fields::special(false, Kind::Quiet),
        Status::INVALID_OPERATION,
    );
    // Match FMA's precedence of an invalid product over a NaN third input.
    if (x.kind == Kind::Infinite && zero(y)) || (y.kind == Kind::Infinite && zero(x)) {
        return invalid;
    }
    for kind in [Kind::Signaling, Kind::Quiet] {
        if let Some(n) = [x, y, d].into_iter().find(|v| v.kind == kind) {
            let flags = if kind == Kind::Signaling {
                Status::INVALID_OPERATION
            } else {
                Status::EMPTY
            };
            return (
                Fields {
                    kind: Kind::Quiet,
                    ..n
                },
                flags,
            );
        }
    }
    let neg = x.neg ^ y.neg ^ d.neg;
    let infinity = Fields::special(neg, Kind::Infinite);
    if x.kind == Kind::Infinite || y.kind == Kind::Infinite {
        return if d.kind == Kind::Infinite {
            invalid
        } else {
            (infinity, Status::EMPTY)
        };
    }
    if d.kind == Kind::Infinite {
        return (Fields::finite(neg, 0, T::LOW), Status::CLAMPED);
    }
    if zero(d) {
        return if zero(x) || zero(y) {
            (invalid.0, invalid.1 | Status::DIVISION_UNDEFINED)
        } else {
            (infinity, Status::DIVISION_BY_ZERO)
        };
    }
    // The 140-digit product fits eight limbs. The guarded quotient keeps
    // a nonzero remainder until the final precision and subnormal cut.
    let q = Value::guarded_quotient(x.product(y), d.wide(), T::P as i64);
    Fields::round_value::<T, N>(&q, mode)
}
