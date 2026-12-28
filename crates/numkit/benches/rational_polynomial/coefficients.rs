//! Benchmark-only integer coefficient products.
use num_bigint::BigInt;

pub(super) fn schoolbook(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    let mut out = vec![BigInt::ZERO; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        if *x == BigInt::ZERO {
            continue;
        }
        for (z, y) in out.iter_mut().skip(i).zip(b) {
            if *y != BigInt::ZERO {
                *z += x * y;
            }
        }
    }
    out
}

fn sum(lo: &[BigInt], hi: &[BigInt]) -> Vec<BigInt> {
    let mut terms = lo.to_vec();
    for (x, y) in terms.iter_mut().zip(hi) {
        *x += y;
    }
    terms
}

// Descending coefficient arrays still convolve by index. Split both
// at m and place the three contributions at offsets 0, m and 2m.
// The short leaf size is experimental, independent of public dispatch.
pub(super) fn karatsuba(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    let min = a.len().min(b.len());
    let m = a.len().max(b.len()).div_ceil(2);
    if min <= 8 || min <= m {
        return schoolbook(a, b);
    }
    let (a0, a1) = a.split_at(m);
    let (b0, b1) = b.split_at(m);
    let mut low = karatsuba(a0, b0);
    let high = karatsuba(a1, b1);
    let mut middle = karatsuba(&sum(a0, a1), &sum(b0, b1));
    for (x, y) in middle.iter_mut().zip(&low) {
        *x -= y;
    }
    for (x, y) in middle.iter_mut().zip(&high) {
        *x -= y;
    }
    low.push(BigInt::ZERO);
    low.extend(high);
    for (x, y) in low.iter_mut().skip(m).zip(middle) {
        *x += y;
    }
    low
}
