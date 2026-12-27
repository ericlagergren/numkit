//! Keep the first four power sums in sparse radix columns. Carry the
//! normalized signed digits of products before adding another term.

mod shape;

use super::{Bins, Column, ExactHigherMoments, Rounded, State};
use crate::{
    ConversionError, Rounding, Status,
    bounded::{Value, product_256},
    reduction::bins::Head,
    traits::integer::extend,
};

/// Radix of one column position, also used by Bins.
const BASE: i128 = 1_000_000_000_000_000_000;

/// Exact polynomial scratch. Each occupied digit has magnitude below BASE.
/// Signed remainders keep a borrow from crossing an empty exponent gap.
struct Radix<const N: usize>(Column<N>);

impl<const N: usize> Radix<N> {
    /// Iterate over nonzero coefficients, ignoring canceled positions.
    fn terms(&self) -> impl Iterator<Item = (i64, i128)> {
        self.0
            .positions
            .iter()
            .copied()
            .zip(self.0.digits.iter().copied())
            .take(self.0.used)
            .filter(|&(_, x)| x != 0)
    }

    /// Add one coefficient and propagate its signed carry. A single product
    /// is below 10^36, or below 2^124 when scaling by the sample count.
    #[expect(
        clippy::indexing_slicing,
        reason = "locate returns an existing slot or the checked free slot"
    )]
    const fn add(&mut self, mut position: i64, mut x: i128) -> Result<(), ConversionError> {
        while x != 0 {
            let i = self.0.locate(position);
            if i == self.0.used {
                if i == N {
                    return Err(ConversionError::Range);
                }
                self.0.positions[i] = position;
                self.0.used += 1;
            }
            x += self.0.digits[i];
            self.0.digits[i] = x % BASE;
            x /= BASE;
            position += 1;
        }
        Ok(())
    }

    /// Restore per-digit bounds after accumulation or merging.
    fn normalize(source: &Column<N>) -> Result<Self, ConversionError> {
        let mut out = Self(Column::EMPTY);
        for (&k, &x) in source
            .positions
            .iter()
            .zip(&source.digits)
            .take(source.used)
        {
            out.add(k, x)?;
        }
        Ok(out)
    }

    /// Multiply by a signed count or a small polynomial coefficient.
    fn scale(&self, factor: i128) -> Result<Self, ConversionError> {
        let mut out = Self(Column::EMPTY);
        for (k, x) in self.terms() {
            out.add(k, x * factor)?;
        }
        Ok(out)
    }

    /// Evaluate a sparse convolution with carries after each product.
    fn mul(&self, rhs: &Self) -> Result<Self, ConversionError> {
        let mut out = Self(Column::EMPTY);
        for (j, x) in self.terms() {
            for (k, y) in rhs.terms() {
                out.add(j + k, x * y)?;
            }
        }
        Ok(out)
    }

    /// Add a scaled polynomial before making any rounding decision.
    fn add_scaled(&mut self, rhs: &Self, factor: i128) -> Result<(), ConversionError> {
        for (k, x) in rhs.terms() {
            self.add(k, x * factor)?;
        }
        Ok(())
    }

    /// Resolve all cancellation before extracting the leading magnitude.
    fn head(&self) -> (Head, bool) {
        let low = self.terms().map(|(k, _)| k).min().unwrap_or(0);
        let mut bins = Bins::new(18 * low);
        loop {
            for (k, x) in self.terms() {
                bins.add(Value::new(x < 0, extend(x.unsigned_abs()), 18 * k));
            }
            if !bins.advance() {
                break;
            }
        }
        bins.finish(1, Rounding::HalfEven)
    }
}

/// Order of the central moment to extract.
#[derive(Clone, Copy)]
enum Order {
    /// Mean squared deviation for standardized moments.
    Second = 2,
    /// Signed cubed deviation.
    Third = 3,
    /// Fourth power of the deviation.
    Fourth = 4,
}

impl<const N: usize> State<N, 4> {
    /// A fourth power has at most 308 digits plus 17 for alignment, so
    /// twenty slots cover every intermediate row. The input and its square
    /// fit in the bounded Value, while the higher powers use convolution.
    fn push_powers(&mut self, x: Value) -> Result<(), ConversionError> {
        let single = |v| {
            let mut c = Column::<20>::EMPTY;
            c.combine(&Column::single(v));
            Radix(c)
        };
        let first = single(x);
        let second = single(Value::new(false, product_256(x.m, x.m), 2 * x.e));
        let third = first.mul(&second)?;
        let fourth = second.mul(&second)?;
        self.merge(&State {
            columns: [first.0, second.0, third.0, fourth.0],
            ex: x.e,
            ey: x.e,
            len: 1,
        })
    }

    /// Return n^k times the kth central moment. The scale is the kth power
    /// of the input unit. Keep all four sums exact through cancellation.
    fn centered(&self, order: Order) -> Result<Radix<N>, ConversionError> {
        if self.len == 0 {
            return Err(ConversionError::Invalid);
        }
        let n = i128::from(self.len);
        let [a, b, c, d] = &self.columns;
        let a = Radix::normalize(a)?;
        let b = Radix::normalize(b)?.scale(n)?;
        let square = a.mul(&a)?;
        match order {
            Order::Second => {
                let mut out = b;
                out.add_scaled(&square, -1)?;
                Ok(out)
            }
            Order::Third => {
                let mut out = Radix::normalize(c)?.scale(n)?.scale(n)?;
                out.add_scaled(&a.mul(&b)?, -3)?;
                out.add_scaled(&square.mul(&a)?, 2)?;
                Ok(out)
            }
            Order::Fourth => {
                let c = Radix::normalize(c)?.scale(n)?.scale(n)?;
                let mut out = Radix::normalize(d)?.scale(n)?.scale(n)?.scale(n)?;
                out.add_scaled(&a.mul(&c)?, -4)?;
                out.add_scaled(&square.mul(&b)?, 6)?;
                out.add_scaled(&square.mul(&square)?, -3)?;
                Ok(out)
            }
        }
    }

    /// Four divisions by u64 remove at most eight of the fourteen leading
    /// radix positions. Six full positions suffice for final rounding.
    fn moment(&self, order: Order) -> Result<Value, ConversionError> {
        let (mut head, neg) = self.centered(order)?.head();
        for _ in 0..order as u8 {
            head = head.divide(self.len);
        }
        Ok(head.value(neg, self.ex * (order as i64)))
    }
}

/// Round once in the input format, retaining the accumulator.
macro_rules! finish {
    ($ty:ty,$name:ident,$round:ident,$exact:ident,$which:ident,$doc:literal) => {
        #[doc=concat!($doc," with explicit rounding and final flags.")]
        ///
        /// # Errors
        ///
        /// Rejects empty input, exhausted scratch capacity and fixed-point overflow.
        pub fn $round(&self, mode: Rounding) -> Rounded<$ty> {
            <$ty>::finish_reduction(self.state.moment(Order::$which)?, mode)
        }
        #[doc=concat!($doc," with ties to even.")]
        ///
        /// # Errors
        ///
        /// Rejects empty input, exhausted scratch capacity and fixed-point overflow.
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

/// Reuse each format's native narrowing and exactness rules.
macro_rules! bounded {
    ($t:ident $(<$($s:ident),+>)? $(where $prec:ident)?, $kind:ident) => {
        impl<const N:usize,$($(const $s:i16),+)?> ExactHigherMoments<crate::$t$(<$($s),+>)?,N> $(where ():crate::NumericPrecision<$prec>)? {
            /// Append one finite observation.
            ///
            /// # Errors
            ///
            /// Rejects nonfinite observations, count overflow or insufficient
            /// capacity without modifying the state.
            pub fn push(&mut self,x:crate::$t$(<$($s),+>)?)->Result<(),ConversionError>{
                self.state.push_powers(x.finite_value().ok_or(ConversionError::NonFinite)?)
            }
            finish!(crate::$t$(<$($s),+>)?,third,third_round,third_exact,Third,"Population third central moment");
            finish!(crate::$t$(<$($s),+>)?,fourth,fourth_round,fourth_exact,Fourth,"Population fourth central moment");
        }
    };
}
crate::traits::decompose::formats!(bounded);
