//! Decimal digits and their exact carry and borrow equations.
//! Keep this module self-contained so CI can load a reviewed revision.

pub(super) const RADIX: u64 = 10_000_000_000_000_000_000;

pub(super) fn domain(x: u64, y: u64, _c: bool) -> bool {
    x < RADIX && y < RADIX
}

pub(super) fn sum(x: u64, y: u64, c: bool, (z, b): (u64, bool)) -> bool {
    let total = u128::from(x) + u128::from(y) + u128::from(c);
    let result = u128::from(z) + u128::from(b) * u128::from(RADIX);
    z < RADIX && result == total
}

pub(super) fn difference(x: u64, y: u64, c: bool, (z, b): (u64, bool)) -> bool {
    let minuend = u128::from(x) + u128::from(b) * u128::from(RADIX);
    let restored = u128::from(z) + u128::from(y) + u128::from(c);
    z < RADIX && restored == minuend
}
