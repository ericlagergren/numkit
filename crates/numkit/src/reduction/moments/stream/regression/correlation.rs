//! Pearson correlation with one rounding. The denominator is an
//! unrounded square root. Compare squared magnitudes on a close call.

use core::cmp::Ordering;

use super::{Bins, ConversionError, Det, Rounding, Value, quotient};
use crate::{
    bounded::{product_128, product_256},
    reduction::{bins::Block, norms::root_prefix},
    traits::integer::{divide, extend, short},
};

/// Hold a fixed number of positions. Empty gaps have no effect on storage.
type Window = Block<32>;

/// Five coefficients of the square of an at-most-82-digit trial.
/// Each is smaller than 3 × 10^72, well within a 256-bit multiplier.
const fn square(q: Value) -> [Value; 5] {
    let base = extend(10u128.pow(36));
    let (high, low) = divide(q.m, base);
    let (top, mid) = divide(high, base);
    let (a, b, c) = (short(low), short(mid), short(top));
    let e = 2 * q.e;
    [
        Value::new(false, product_128(a, a), e),
        Value::new(false, product_128(2 * a, b), e + 36),
        Value::new(
            false,
            product_128(b, b).wrapping_add(product_128(2 * a, c)),
            e + 72,
        ),
        Value::new(false, product_128(2 * b, c), e + 108),
        Value::new(false, product_128(c, c), e + 144),
    ]
}

/// Unnormalized signed digits at their absolute radix positions.
fn digits(block: &Window) -> impl Iterator<Item = (i128, i64)> {
    block
        .bins
        .iter()
        .take(block.used)
        .copied()
        .enumerate()
        .filter(|&(_, x)| x != 0)
        .map(|(i, x)| (x, block.low + i as i64))
}

impl Det<'_> {
    /// A signed i32 exponent (twice that for products) gives fewer than
    /// 2^30 possible input radix positions. Each determinant coefficient
    /// is below 10 × 2^30 × 10^18 < 2^94, including the count term.
    fn blocks(self, mut visit: impl FnMut(&Window)) {
        let mut low = self.low().div_euclid(18);
        loop {
            let mut block = Window::new(low);
            self.terms(|term| block.add(term));
            if block.used != 0 {
                visit(&block);
            }
            if block.next == i64::MAX {
                break;
            }
            low = block.next;
        }
    }

    /// Pair signed digits to avoid forming four-way products of the
    /// original sums. Each product needs at most 188 bits of magnitude.
    fn product(self, other: Self, mut emit: impl FnMut(Value)) {
        self.blocks(|left| {
            other.blocks(|right| {
                for (a, i) in digits(left) {
                    for (b, j) in digits(right) {
                        emit(Value::new(
                            (a < 0) ^ (b < 0),
                            product_128(a.unsigned_abs(), b.unsigned_abs()),
                            18 * (i + j),
                        ));
                    }
                }
            });
        });
    }

    /// Exact sum before extracting the 91 or more significant digits
    /// needed by the weighted quotient estimator.
    fn root_product(self, other: Self) -> Value {
        let mut bins = Bins::new(self.low() + other.low());
        loop {
            self.product(other, |term| bins.add(term));
            if !bins.advance() {
                break;
            }
        }
        let (head, _) = bins.finish(1, Rounding::HalfEven);
        root_prefix::<11>(head, (self.quantum + other.quantum) / 2)
    }

    /// Sign of Dxy² − q² Dxx Dyy, independent of the sign of Dxy.
    fn compare_square(self, xx: Self, yy: Self, q: Value) -> Ordering {
        let factors = square(q);
        let mut bins = Bins::new((2 * self.low()).min(xx.low() + yy.low() + 2 * q.e));
        loop {
            self.product(self, |term| bins.add(term));
            xx.product(yy, |term| {
                for factor in &factors {
                    if !factor.exact_zero() {
                        bins.add(Value::new(
                            !term.neg,
                            product_256(term.m, factor.m),
                            term.e + factor.e,
                        ));
                    }
                }
            });
            if !bins.advance() {
                break;
            }
        }
        let (head, neg) = bins.finish(1, Rounding::HalfEven);
        if head.value(neg, 0).exact_zero() {
            Ordering::Equal
        } else if neg {
            Ordering::Less
        } else {
            Ordering::Greater
        }
    }

    /// A zero variance in either column makes Pearson's ratio undefined.
    pub(super) fn correlation(self, xx: Self, yy: Self) -> Result<Value, ConversionError> {
        quotient(self.value(), xx.root_product(yy), 0, |q| {
            self.compare_square(xx, yy, q)
        })
    }
}
