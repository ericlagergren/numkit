//! Outward arithmetic-geometric iteration on positive, distinct inputs.

use core::cmp::Ordering;

use crate::bounded::{Value, Wide, digits, greater, mul_digit, power, product_256};

/// A 77-digit coefficient fits in four limbs and its square in eight.
const WIDTH: i64 = 77;

/// Compare positive endpoints by subtracting with a sticky tail.
pub(super) const fn compare(a: Value, b: Value) -> Ordering {
    a.sum(Value { neg: true, ..b }, false).compare_zero()
}

/// Round toward zero or toward +infinity, keeping the exponent unbounded
/// by the destination word. A carry must still leave at most WIDTH digits.
const fn directed(v: Value, upper: bool) -> Value {
    let cut = digits(v.m) - WIDTH;
    if cut <= 0 {
        // A non-square always supplies at least one guard digit.
        debug_assert!(!v.tail);
        return v;
    }
    let (q, lost, _) = v.cut(cut);
    let mut m = q;
    if upper && lost {
        m = m.wrapping_add(Wide::ONE);
        if !greater(power(WIDTH as usize), m) {
            return Value::new(false, power(WIDTH as usize - 1), v.e + cut + 1);
        }
    }
    Value::new(false, m, v.e + cut)
}

/// Both coordinates must use the same old pair. Each operation is
/// increasing in both positive arguments.
const fn step((g, a): (Value, Value), upper: bool) -> (Value, Value) {
    let product = Value::new(false, product_256(g.m, a.m), g.e + a.e);
    let root = directed(product.sqrt(WIDTH), upper);

    // The sum keeps 81 leading positions even across the widest gap.
    // Enclose any lost fraction *before* multiplying by 5 for division by 2.
    let sum = g.sum(a, false);
    let m = if upper && sum.tail {
        sum.m.wrapping_add(Wide::ONE)
    } else {
        sum.m
    };
    let half = Value::new(false, mul_digit(m, 5), sum.e - 1);
    (root, directed(half, upper))
}

/// Lower and upper bounds on both iterates. The exact common limit is
/// strictly above the lower geometric and below the upper arithmetic.
pub(super) struct Bounds {
    /// Both coordinates rounded down.
    lower: (Value, Value),
    /// Both coordinates rounded up.
    upper: (Value, Value),
}

impl Bounds {
    /// The first step is symmetric, so the initial order is immaterial.
    pub(super) const fn new(x: Value, y: Value) -> Self {
        Self {
            lower: (x, y),
            upper: (x, y),
        }
    }

    /// Advance both pairs and return the inside limits for rounding.
    pub(super) const fn advance(&mut self, p: i64) -> (Value, Value) {
        self.lower = step(self.lower, false);
        self.upper = step(self.upper, true);
        (
            inside(self.lower.0, p, false),
            inside(self.upper.1, p, true),
        )
    }

    /// Excluding the rounded value proves inexactness, even if both
    /// projections would signal INEXACT with that value in the interval.
    pub(super) const fn excludes(&self, result: Value) -> bool {
        !compare(result, self.lower.0).is_gt() || !compare(result, self.upper.1).is_lt()
    }
}

/// Project the open side of an endpoint. With at least p+2 digits, even
/// the predecessor of a power of ten retains a guard digit. A positive
/// sticky fraction then fixes the side of any tie or exact boundary.
const fn inside(mut v: Value, p: i64, upper: bool) -> Value {
    let shift = p + 2 - digits(v.m);
    if shift > 0 {
        v.m = v.m.wrapping_mul(power(shift as usize));
        v.e -= shift;
    }
    if upper {
        v.m = v.m.wrapping_sub(Wide::ONE);
    }
    v.tail = true;
    v
}
