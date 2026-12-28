//! Independent integer arithmetic for planar geometry tests.
use num_bigint::BigInt;

pub(super) fn integer(x: f64) -> BigInt {
    // x × 2¹⁰⁷⁴ directly from its binary encoding.
    let bits = x.to_bits();
    let e = ((bits >> 52) & 2047) as usize;
    assert!(e < 2047);
    let mut m = bits & ((1 << 52) - 1);
    if e != 0 {
        m |= 1 << 52;
    }
    let z = BigInt::from(m) << e.saturating_sub(1);
    if bits >> 63 == 0 { z } else { -z }
}

pub(super) type Pair = [BigInt; 2];

pub(super) fn det([x, y]: &Pair, [u, v]: &Pair, [a, b]: &Pair) -> BigInt {
    x * v + u * b + a * y - y * u - v * a - b * x
}

pub(super) fn norm([x, y]: &Pair) -> BigInt {
    x * x + y * y
}
