//! Dimensionless shape statistics. Clear the powers of n before
//! standardizing. Resolve close calls on the original integer polynomials.
use core::cmp::Ordering;

use super::{
    Bins, Column, ConversionError, ExactHigherMoments, Order, Radix, Rounded, Rounding, State,
    Status, Value, extend,
};
use crate::{
    Population,
    bounded::Wide,
    reduction::{bins::trim, norms::root, weighted::estimate},
};

/// Choose the dimensionless statistic and its sample correction.
#[derive(Clone, Copy)]
enum Shape {
    /// Signed square root of the squared skewness.
    Skewness,
    /// Standardized fourth moment minus three, with optional adjustment.
    Excess,
}

impl<const N: usize> Radix<N> {
    /// Compare |numerator| with denominator times the positive candidate
    /// (or its square). The trial has at most 82 digits. Twenty positions
    /// suffice for its square including at most 34 digits of alignment.
    fn compare(
        &self,
        denominator: &Self,
        negative: bool,
        q: Value,
        square: bool,
    ) -> Result<Ordering, ConversionError> {
        let mut trial = Radix(Column::<20>::EMPTY);
        trial
            .0
            .combine(&Column::single(Value::new(false, q.m, q.e)));
        if square {
            trial = trial.mul(&trial)?;
        }
        let low = |r: &Self| r.terms().map(|(k, _)| k).min().unwrap_or(0);
        let shift = trial.terms().map(|(k, _)| k).min().unwrap_or(0);
        let mut bins = Bins::new(18 * low(self).min(low(denominator) + shift));
        loop {
            for (k, x) in self.terms() {
                bins.add(Value::new(
                    (x < 0) ^ negative,
                    extend(x.unsigned_abs()),
                    18 * k,
                ));
            }
            for (j, x) in denominator.terms() {
                for (k, y) in trial.terms() {
                    let term = x * y;
                    bins.add(Value::new(
                        term > 0,
                        extend(term.unsigned_abs()),
                        18 * (j + k),
                    ));
                }
            }
            if !bins.advance() {
                break;
            }
        }
        let (h, neg) = bins.finish(1, Rounding::HalfEven);
        Ok(if h.value(neg, 0).exact_zero() {
            Ordering::Equal
        } else if neg {
            Ordering::Less
        } else {
            Ordering::Greater
        })
    }

    /// Form a signed ratio, or a signed square root of a nonnegative ratio.
    /// The estimator truncates the numerator and rounds the denominator up.
    /// Each root keeps at least 82 digits, so at 80 decimal places in the
    /// normalized quotient the trial may be at most two units too low.
    fn ratio(
        &self,
        denominator: &Self,
        square: bool,
        negative_root: bool,
    ) -> Result<Value, ConversionError> {
        let (a, negative) = self.head();
        let (b, _) = denominator.head();
        let (mut num, den) = if square {
            (root(a, 0), root(b, 0))
        } else {
            (a.value(negative, 0), b.value(false, 0))
        };
        if den.exact_zero() {
            return Err(ConversionError::DivisionByZero);
        }
        if num.exact_zero() {
            return Ok(Value::new(false, Wide::ZERO, 0));
        }
        if square {
            num.neg = negative_root;
        }
        let mut q = estimate(num, den, 0);
        if num.tail || den.tail {
            // Test each of the three possible floors, starting with the
            // estimate. Never return an uncertified result.
            for correction in 0..=2 {
                let next = Value {
                    m: q.m.wrapping_add(Wide::ONE),
                    ..q
                };
                match self.compare(denominator, negative, next, square)? {
                    Ordering::Less => {
                        q.tail = !self.compare(denominator, negative, q, square)?.is_eq();
                        break;
                    }
                    _ if correction == 2 => return Err(ConversionError::Range),
                    Ordering::Equal => {
                        q = next;
                        q.tail = false;
                        break;
                    }
                    Ordering::Greater => q = next,
                }
            }
        }
        Ok(trim(q, 0))
    }
}

impl<const N: usize> State<N, 4> {
    /// T₂ is n² times the population variance. A constant column gives no
    /// scale for standardization, even when the numerator is also zero.
    fn shape(&self, kind: Shape, population: Population) -> Result<Value, ConversionError> {
        let sample = population == Population::Sample;
        let n = i128::from(self.len);
        let minimum = match kind {
            Shape::Skewness => 3,
            Shape::Excess => 4,
        };
        if self.len == 0 || (sample && n < minimum) {
            return Err(ConversionError::Invalid);
        }
        let variance = self.centered(Order::Second)?;
        if variance.head().0.value(false, 0).exact_zero() {
            return Err(ConversionError::DivisionByZero);
        }
        let square = variance.mul(&variance)?;
        match kind {
            Shape::Skewness => {
                let third = self.centered(Order::Third)?;
                let mut num = third.mul(&third)?;
                let mut den = square.mul(&variance)?;
                if sample {
                    num = num.scale(n)?.scale(n - 1)?;
                    den = den.scale(n - 2)?.scale(n - 2)?;
                }
                num.ratio(&den, true, third.head().1)
            }
            Shape::Excess => {
                let mut num = self.centered(Order::Fourth)?;
                let mut den = square;
                if sample {
                    num = num.scale(n + 1)?;
                    num.add_scaled(&den.scale(n - 1)?, -3)?;
                    num = num.scale(n - 1)?;
                    den = den.scale(n - 2)?.scale(n - 3)?;
                } else {
                    num.add_scaled(&den, -3)?;
                }
                num.ratio(&den, false, false)
            }
        }
    }
}

/// Keep the population convention explicit in each call.
macro_rules! finish {
    ($ty:ty,$name:ident,$round:ident,$exact:ident,$which:ident,$doc:literal) => {
        #[doc=concat!($doc," with explicit rounding and final flags.")]
        ///
        /// # Errors
        ///
        /// Rejects too few rows, zero variance, scratch exhaustion or fixed-point overflow.
        pub fn $round(&self, population: Population, mode: Rounding) -> Rounded<$ty> {
            <$ty>::finish_reduction(self.state.shape(Shape::$which, population)?, mode)
        }
        #[doc=concat!($doc," with ties to even.")]
        ///
        /// # Errors
        ///
        /// Rejects too few rows, zero variance, scratch exhaustion or fixed-point overflow.
        pub fn $name(&self, population: Population) -> Result<$ty, ConversionError> {
            Ok(self.$round(population, Rounding::HalfEven)?.0)
        }
        #[doc=concat!($doc," requiring exact representation.")]
        ///
        /// # Errors
        ///
        /// Also rejects inexact results.
        pub fn $exact(&self, population: Population) -> Result<$ty, ConversionError> {
            exact!(self.$round(population, Rounding::HalfEven))
        }
    };
}

/// Expose the two standardized moments for every bounded format.
macro_rules! bounded {
    ($t:ident $(<$($s:ident),+>)? $(where $prec:ident)?, $kind:ident) => {
        impl<const N:usize,$($(const $s:i16),+)?> ExactHigherMoments<crate::$t$(<$($s),+>)?,N> $(where ():crate::NumericPrecision<$prec>)? {
            finish!(crate::$t$(<$($s),+>)?,skewness,skewness_round,skewness_exact,Skewness,"Skewness, Fisher–Pearson adjusted for samples of at least three");
            finish!(crate::$t$(<$($s),+>)?,excess_kurtosis,excess_kurtosis_round,excess_kurtosis_exact,Excess,"Excess kurtosis, bias corrected for samples of at least four");
        }
    };
}
crate::traits::decompose::formats!(bounded);
