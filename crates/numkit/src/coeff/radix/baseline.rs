//! Original specification for local runs and initial adoption. CI can
//! replace this module with the base revision's independent contract.

const RADIX: u128 = 10_000_000_000_000_000_000;

pub(super) fn domain(x: u64, y: u64, _c: bool) -> bool {
    u128::from(x) < RADIX && u128::from(y) < RADIX
}

pub(super) fn sum(x: u64, y: u64, c: bool, (z, b): (u64, bool)) -> bool {
    let total = u128::from(x) + u128::from(y) + u128::from(c);
    b == (total >= RADIX) && u128::from(z) == if b { total - RADIX } else { total }
}

pub(super) fn difference(x: u64, y: u64, c: bool, (z, b): (u64, bool)) -> bool {
    let x = u128::from(x);
    let rhs = u128::from(y) + u128::from(c);
    b == (x < rhs) && u128::from(z) == (if b { x + RADIX } else { x }) - rhs
}
