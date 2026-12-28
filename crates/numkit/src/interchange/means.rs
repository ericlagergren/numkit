//! Single-rounding pairwise means for finite nonnegative decimal words.

use crate::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Rounding, Status,
    bounded::{Value, Wide, digits, power, product_256},
};

/// Guard the quotient 2ab/(a+b) for positive words of precision p <= 70.
const fn harmonic(a: Value, b: Value, p: i64) -> Value {
    let gap = b.adjusted() - a.adjusted();
    if gap.abs() > p + 2 {
        // Let x be the smaller input, y the larger. Write 2x = M*U with
        // p+2 digits in M. Since x/y < 10^(1-|gap|), the correction
        // M*x/(x+y) is strictly between 0 and 1. Even across a decade,
        // M-1 retains at least p+1 digits and has a nonzero tail.
        let x = if gap > 0 { a } else { b };
        let twice = x.m.wrapping_add(x.m);
        let shift = p + 2 - digits(twice);
        let m = twice.wrapping_mul(power(shift as usize));
        return Value {
            m: m.wrapping_sub(Wide::ONE),
            e: x.e - shift,
            neg: false,
            tail: true,
        };
    }

    // After aligning at the smaller quantum, each coefficient has at
    // most p+|gap| digits. Their sum has <= 2p+3 <= 143 digits, and the
    // doubled coefficient product has <= 141. Both fit in eight limbs.
    let e = if a.e < b.e { a.e } else { b.e };
    let left = a.m.wrapping_mul(power((a.e - e) as usize));
    let right = b.m.wrapping_mul(power((b.e - e) as usize));
    let d = Value::new(false, left.wrapping_add(right), e);
    let product = product_256(a.m, b.m);
    let n = Value::new(false, product.wrapping_add(product), a.e + b.e);
    Value::guarded_quotient(n, d, p)
}

/// The two means share a domain and positive-zero convention.
macro_rules! means {
    ($($t:ty),+) => {$(
        impl $t {
            /// Geometric mean, rounded to nearest with ties to even.
            /// See [`Self::geometric_mean_round`] for the domain.
            pub const fn geometric_mean(self, b: Self) -> Self {
                self.geometric_mean_round(b, Rounding::HalfEven).0
            }

            /// Round the square root of the exact product once in `mode`.
            /// The preferred exponent is the floor of the average input
            /// exponent. The product may exceed this format's range.
            ///
            /// NaNs propagate first. Infinities and negative nonzero inputs
            /// signal [`Status::INVALID_OPERATION`]. For a valid pair either
            /// sign of zero produces positive zero.
            pub const fn geometric_mean_round(self, b: Self, mode: Rounding) -> (Self, Status) {
                self.pair_mean(b, mode, false)
            }

            /// Harmonic mean, rounded to nearest with ties to even.
            /// See [`Self::harmonic_mean_round`] for the domain.
            pub const fn harmonic_mean(self, b: Self) -> Self {
                self.harmonic_mean_round(b, Rounding::HalfEven).0
            }

            /// Round `2xy / (x+y)` once in `mode`, preferring the larger
            /// input exponent. The domain follows [`Self::geometric_mean_round`],
            /// including a positive zero result for two zeros.
            pub const fn harmonic_mean_round(self, b: Self, mode: Rounding) -> (Self, Status) {
                self.pair_mean(b, mode, true)
            }

            /// Handle exceptions before either positive-input kernel.
            const fn pair_mean(self, b: Self, mode: Rounding, use_harmonic: bool) -> (Self, Status) {
                if self.is_nan() || b.is_nan() {
                    return self.const_add_round(b, mode);
                }
                if self.is_infinite() || b.is_infinite() {
                    return (Self::NAN, Status::INVALID_OPERATION);
                }
                let x = self.fields().wide();
                let y = b.fields().wide();
                if (x.neg && !x.exact_zero()) || (y.neg && !y.exact_zero()) {
                    return (Self::NAN, Status::INVALID_OPERATION);
                }
                if x.exact_zero() || y.exact_zero() {
                    return (Self::ZERO, Status::EMPTY);
                }
                let p = Self::DIGITS as i64;
                let value = if use_harmonic {
                    harmonic(x, y, p)
                } else {
                    Value::new(false, product_256(x.m, y.m), x.e + y.e).sqrt(p)
                };
                Self::reduction_round(value, mode)
            }
        }
    )+};
}

means!(
    Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
);
