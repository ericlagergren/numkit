//! Solve the two normal equations by determinants. Avoid a rounded
//! covariance, a rounded variance and the use of a rounded slope in the
//! intercept. Each determinant is a difference of two exact products.

mod correlation;

use core::cmp::Ordering;

use super::{Bins, Column, ExactRegression, Rounded, State};
use crate::{
    ConversionError, Rounding, Status,
    bounded::{Value, Wide, product_128},
    reduction::{
        bins::trim,
        weighted::{estimate, subtract_product},
    },
};

/// A column or the single integer count at radix position zero.
#[derive(Clone, Copy)]
struct Sum<'a> {
    /// Signed contributions, each below 2^124 in magnitude.
    digits: &'a [i128],
    /// Distinct positions in powers of 10^18.
    positions: &'a [i64],
}

impl<const N: usize> Column<N> {
    /// Borrow the live prefix. No reordering is needed.
    const fn sum(&self) -> Sum<'_> {
        Sum {
            digits: self.digits.split_at(self.used).0,
            positions: self.positions.split_at(self.used).0,
        }
    }
}

impl Sum<'_> {
    /// Iterate a sparse polynomial, skipping canceled coefficients.
    fn terms(self) -> impl Iterator<Item = (i128, i64)> {
        self.digits
            .iter()
            .copied()
            .zip(self.positions.iter().copied())
            .filter(|&(x, _)| x != 0)
    }
}

/// The determinant ab − cd. Each product involves at most two columns.
#[derive(Clone, Copy)]
struct Det<'a> {
    /// Factors of the positive product.
    add: (Sum<'a>, Sum<'a>),
    /// Factors of the negative product.
    sub: (Sum<'a>, Sum<'a>),
    /// Finest decimal exponent of the unaligned products.
    quantum: i64,
}

impl Det<'_> {
    /// Each operand loses at most 17 places when aligned to the radix.
    const fn low(self) -> i64 {
        self.quantum - 34
    }

    /// Products have fewer than 249 bits. Each term therefore occupies
    /// at most five radix positions. A given position receives at most
    /// 5N digits per product because positions within a column are unique.
    fn terms(self, mut emit: impl FnMut(Value)) {
        for ((left, right), subtract) in [(self.add, false), (self.sub, true)] {
            for (a, i) in left.terms() {
                for (b, j) in right.terms() {
                    emit(Value::new(
                        (a < 0) ^ (b < 0) ^ subtract,
                        product_128(a.unsigned_abs(), b.unsigned_abs()),
                        18 * (i + j),
                    ));
                }
            }
        }
    }

    /// Resolve cancellation before taking a leading prefix.
    fn value(self) -> Value {
        let mut bins = Bins::new(self.low());
        loop {
            self.terms(|t| bins.add(t));
            if !bins.advance() {
                break;
            }
        }
        let (head, neg) = bins.finish(1, Rounding::HalfEven);
        head.value(neg, self.quantum)
    }

    /// Compare |self| with |q| times the positive divisor. The signed
    /// residual has the numerator's sign exactly when the trial is low.
    fn compare(self, divisor: Self, q: Value) -> Ordering {
        let mut bins = Bins::new(self.low().min(divisor.low() + q.e));
        loop {
            self.terms(|t| bins.add(t));
            divisor.terms(|t| subtract_product(&mut bins, t, q));
            if !bins.advance() {
                break;
            }
        }
        let (head, neg) = bins.finish(1, Rounding::HalfEven);
        if head.value(neg, 0).exact_zero() {
            Ordering::Equal
        } else if neg == q.neg {
            Ordering::Greater
        } else {
            Ordering::Less
        }
    }
}

/// The weighted mean estimator gives the truncated quotient or its
/// predecessor. When a prefix lost digits, compare the original expressions
/// to certify the last digit and whether the division was exact.
fn quotient(
    n: Value,
    d: Value,
    preferred: i64,
    compare: impl Fn(Value) -> Ordering,
) -> Result<Value, ConversionError> {
    if d.exact_zero() {
        return Err(ConversionError::DivisionByZero);
    }
    if n.exact_zero() {
        return Ok(Value::new(false, Wide::ZERO, preferred));
    }
    let mut q = estimate(n, d, preferred);
    if n.tail || d.tail {
        let next = Value {
            m: q.m.wrapping_add(Wide::ONE),
            ..q
        };
        match compare(next) {
            Ordering::Less => q.tail = !compare(q).is_eq(),
            side => {
                q = next;
                q.tail = side.is_gt();
            }
        }
    }
    Ok(trim(q, preferred))
}

/// Regression and correlation coefficients.
#[derive(Clone, Copy)]
enum Coefficient {
    /// Change in y per unit x.
    Slope,
    /// Value at x = 0.
    Intercept,
    /// Pearson product-moment correlation.
    Correlation,
}

impl<const N: usize> State<N, 5> {
    /// Cramer's rule cancels the common scalings before division.
    fn coefficient(&self, which: Coefficient) -> Result<Value, ConversionError> {
        if self.len == 0 {
            return Err(ConversionError::Invalid);
        }
        let count = Sum {
            digits: &[i128::from(self.len)],
            positions: &[0],
        };
        let [xy, x, y, xx, yy] = &self.columns;
        let (xy, x, y, xx) = (xy.sum(), x.sum(), y.sum(), xx.sum());
        let divisor = Det {
            add: (count, xx),
            sub: (x, x),
            quantum: 2 * self.ex,
        };
        let numerator = match which {
            Coefficient::Slope | Coefficient::Correlation => Det {
                add: (count, xy),
                sub: (x, y),
                quantum: self.ex + self.ey,
            },
            Coefficient::Intercept => Det {
                add: (xx, y),
                sub: (xy, x),
                quantum: 2 * self.ex + self.ey,
            },
        };
        if matches!(which, Coefficient::Correlation) {
            let other = Det {
                add: (count, yy.sum()),
                sub: (y, y),
                quantum: 2 * self.ey,
            };
            return numerator.correlation(divisor, other);
        }
        quotient(
            numerator.value(),
            divisor.value(),
            numerator.quantum - divisor.quantum,
            |q| numerator.compare(divisor, q),
        )
    }
}

/// Narrow once, independently for each coefficient.
macro_rules! finish {
    ($ty:ty,$name:ident,$round:ident,$exact:ident,$which:ident,$doc:literal) => {
        #[doc=concat!($doc," with explicit rounding and final flags.")]
        ///
        /// # Errors
        ///
        /// Rejects empty input, constant x and fixed-point overflow.
        /// Correlation also rejects constant y.
        pub fn $round(&self, mode: Rounding) -> Rounded<$ty> {
            <$ty>::finish_reduction(self.state.coefficient(Coefficient::$which)?, mode)
        }
        #[doc=concat!($doc," with ties to even.")]
        ///
        /// # Errors
        ///
        /// Rejects empty input, constant x and fixed-point overflow.
        /// Correlation also rejects constant y.
        pub fn $name(&self) -> Result<$ty, ConversionError> {
            Ok(self.$round(Rounding::HalfEven)?.0)
        }
        #[doc=concat!($doc," requiring exact representation.")]
        ///
        /// # Errors
        ///
        /// Also rejects inexact results.
        pub fn $exact(&self) -> Result<$ty, ConversionError> {
            exact!(self.$round(Rounding::HalfEven))
        }
    };
}

/// Decode only the incoming pair. No partial state escapes a failed push.
macro_rules! bounded {
    ($t:ident $(<$($s:ident),+>)? $(where $prec:ident)?, $kind:ident) => {
        impl<const N:usize,$($(const $s:i16),+)?> ExactRegression<crate::$t$(<$($s),+>)?,N> $(where ():crate::NumericPrecision<$prec>)? {
            /// Append a finite (x, y) pair.
            ///
            /// # Errors
            ///
            /// Rejects nonfinite observations, count overflow or insufficient
            /// capacity without modifying the state.
            pub const fn push(&mut self,x:crate::$t$(<$($s),+>)?,y:crate::$t$(<$($s),+>)?)->Result<(),ConversionError>{
                let (Some(a),Some(b))=(x.finite_value(),y.finite_value()) else {return Err(ConversionError::NonFinite)};
                self.state.push(a,b)
            }
            finish!(crate::$t$(<$($s),+>)?,correlation,correlation_round,correlation_exact,Correlation,"Pearson correlation");
            finish!(crate::$t$(<$($s),+>)?,slope,slope_round,slope_exact,Slope,"Least-squares slope");
            finish!(crate::$t$(<$($s),+>)?,intercept,intercept_round,intercept_exact,Intercept,"Least-squares intercept");
        }
    };
}
crate::traits::decompose::formats!(bounded);
