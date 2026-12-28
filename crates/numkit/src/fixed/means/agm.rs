//! Enclose both AGM iterates at a fixed precision with separate exponents.

use ruint::aliases::U1024 as Int;

use crate::{
    bounded::{Value, Wide},
    elementary::{
        arith::{div_rem, isqrt, lt, narrow, product, word},
        small, ten,
    },
};

/// First significand on the normalized grid.
const ONE: Int = small::one();

/// Exclusive upper limit for normalized significands.
const TEN: Int = ten(small::PLACES + 1);

/// Positive m × 10^e with ONE ≤ m < TEN.
#[derive(Clone, Copy)]
struct Point {
    /// Integer significand including 150 fractional places.
    m: Int,
    /// Power of ten multiplying the integer.
    e: i64,
}

/// Divide a nonnegative integer by a positive one, rounding up if requested.
const fn directed(m: Int, divisor: Int, upper: bool) -> Int {
    let (q, r) = div_rem(m, divisor);
    if upper && !r.const_is_zero() {
        q.wrapping_add(Int::ONE)
    } else {
        q
    }
}

impl Point {
    /// Each input has at most 77 digits, so normalization is exact.
    const fn new(x: Value) -> Self {
        Self {
            m: small::significand(x.m),
            e: x.adjusted() - small::PLACES,
        }
    }

    /// The product lies below 10^303 even after making its exponent even.
    const fn geometric(self, other: Self, upper: bool) -> Self {
        let e = self.e + other.e;
        let mut square = product(self.m, other.m);
        if e & 1 != 0 {
            square = product(square, word(10));
        }
        let mut m = isqrt(square);
        if upper && lt(product(m, m), square) {
            m = m.wrapping_add(Int::ONE);
        }
        let e = e >> 1;
        if lt(m, TEN) {
            Self { m, e }
        } else {
            Self {
                m: directed(m, word(10), upper),
                e: e + 1,
            }
        }
    }

    /// Align the smaller exponent on the coarser grid before halving.
    /// Rounding both operations in the same direction encloses their sum.
    const fn arithmetic(self, other: Self, upper: bool) -> Self {
        let (a, b) = if self.e >= other.e {
            (self, other)
        } else {
            (other, self)
        };
        let gap = a.e - b.e;
        let low = if gap > small::PLACES {
            if upper { Int::ONE } else { Int::ZERO }
        } else if gap == 0 {
            b.m
        } else {
            directed(b.m, ten(gap), upper)
        };
        let mut sum = a.m.wrapping_add(low);
        if upper {
            sum = sum.wrapping_add(Int::ONE);
        }
        let m = sum.wrapping_shr(1);
        if lt(m, ONE) {
            Self {
                m: product(m, word(10)),
                e: a.e - 1,
            }
        } else {
            Self { m, e: a.e }
        }
    }

    /// Approach each strict bound from inside. All fitting grid points
    /// and midpoints at this magnitude lie on the working grid.
    const fn inside(self, upper: bool) -> Value {
        let m = narrow(self.m);
        Value {
            neg: false,
            m: if upper { m.wrapping_sub(Wide::ONE) } else { m },
            e: self.e,
            tail: true,
        }
    }
}

/// A geometric and an arithmetic coordinate, both rounded the same way.
type Pair = (Point, Point);

/// Compute both coordinates using only the previous pair.
const fn step((a, b): Pair, upper: bool) -> Pair {
    (a.geometric(b, upper), a.arithmetic(b, upper))
}

/// Outward bounds on the two exact iterates.
pub(super) struct Bounds {
    /// Both coordinates rounded down.
    lo: Pair,
    /// Both coordinates rounded up.
    hi: Pair,
}

impl Bounds {
    /// Equal positive inputs are handled before any iteration.
    pub(super) const fn new(x: Value, y: Value) -> Option<Self> {
        let a = Point::new(x);
        let b = Point::new(y);
        if a.e == b.e && a.m.const_eq(&b.m) {
            None
        } else {
            Some(Self {
                lo: (a, b),
                hi: (a, b),
            })
        }
    }

    /// For distinct positive inputs the common limit stays strictly
    /// between the exact geometric and arithmetic coordinates.
    pub(super) const fn advance(&mut self) -> (Value, Value) {
        self.lo = step(self.lo, false);
        self.hi = step(self.hi, true);
        (self.lo.0.inside(false), self.hi.1.inside(true))
    }
}
