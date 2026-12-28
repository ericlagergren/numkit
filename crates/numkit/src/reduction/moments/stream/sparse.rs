//! Single-column reductions sharing the sparse moment representation.
use core::marker::PhantomData;

use super::{Bins, Column, term};
use crate::{
    Bid256, Compact64, ConversionError, DotNetDecimal, Dpd256, Rounding, Scaled96, Scaled128,
    Scaled256, Status,
    bounded::{Value, compact::POW10, product_256},
};

impl Column<10> {
    /// Split a coefficient below 10^19 across at most two radix positions.
    /// The decimal shift is at most 17, so the aligned magnitude is below
    /// 10^36. Divide first to keep both digits and the product in u64.
    #[expect(
        clippy::indexing_slicing,
        reason = "shift is in 0..18, at most two nonzero digits"
    )]
    const fn aligned(x: Value) -> Self {
        let [m, 0, 0, 0, 0, 0, 0, 0] = x.m.into_limbs() else {
            return Self::single(x);
        };
        if m >= POW10[19] as u64 {
            return Self::single(x);
        }
        let k = x.e.div_euclid(18);
        let shift = x.e.rem_euclid(18) as usize;
        let divisor = POW10[18 - shift] as u64;
        let lo = m % divisor * POW10[shift] as u64;
        let hi = m / divisor;
        let mut out = Self::EMPTY;
        if lo != 0 {
            out.positions[0] = k;
            out.digits[0] = if x.neg { -(lo as i128) } else { lo as i128 };
            out.used = 1;
        }
        if hi != 0 {
            out.positions[out.used] = k + 1;
            out.digits[out.used] = if x.neg { -(hi as i128) } else { hi as i128 };
            out.used += 1;
        }
        out
    }
}

/// A sparse signed sum with quantum and zero-sign history.
#[derive(Clone, Debug)]
struct Sum<const N: usize> {
    /// One signed total per occupied radix position.
    column: Column<N>,
    /// Number of accepted terms, including zeros.
    count: u64,
    /// Minimum exponent, zero for the empty state.
    quantum: i64,
    /// One bit per observed sign.
    signs: u8,
}

impl<const N: usize> Sum<N> {
    /// Empty states round to positive zero.
    const EMPTY: Self = Self {
        column: Column::EMPTY,
        count: 0,
        quantum: 0,
        signs: 0,
    };

    /// Check both failure modes before modifying any field.
    const fn merge<const M: usize>(&mut self, rhs: &Sum<M>) -> Result<(), ConversionError> {
        let Some(count) = self.count.checked_add(rhs.count) else {
            return Err(ConversionError::Range);
        };
        if !self.column.fits(&rhs.column) {
            return Err(ConversionError::Range);
        }
        if rhs.count != 0 && (self.count == 0 || rhs.quantum < self.quantum) {
            self.quantum = rhs.quantum;
        }
        self.column.combine(&rhs.column);
        self.signs |= rhs.signs;
        self.count = count;
        Ok(())
    }

    /// A single aligned product occupies at most ten positions.
    const fn push(&mut self, v: Value) -> Result<(), ConversionError> {
        self.merge(&Sum::<10> {
            column: Column::aligned(v),
            count: 1,
            quantum: v.e,
            signs: if v.neg { 2 } else { 1 },
        })
    }

    /// Replay the occupied positions only. Normalization handles borrow
    /// through arbitrary gaps and keeps a sticky bit through division.
    #[expect(
        clippy::indexing_slicing,
        reason = "used is bounded by column capacity"
    )]
    const fn finish(&self, d: u64, mode: Rounding) -> Value {
        let mut out = Bins::new(self.quantum);
        loop {
            let mut i = 0;
            while i < self.column.used {
                term(
                    &mut out,
                    self.column.digits[i],
                    1,
                    18 * self.column.positions[i],
                    false,
                );
                i += 1;
            }
            if !out.advance() {
                break;
            }
        }
        let (head, neg) = out.finish(self.signs, mode);
        head.divide(d).value(neg, self.quantum)
    }
}

/// Identical lifecycle with separate sum and dot type identities.
macro_rules! accumulator {
    ($(#[$doc:meta])* $name:ident) => {
        $(#[$doc])*
        #[derive(Clone,Debug)]
        pub struct $name<T,const N:usize=32>(Sum<N>,PhantomData<T>);
        impl<T,const N:usize> Default for $name<T,N>{
            fn default()->Self{Self::new()}
        }
        impl<T,const N:usize> $name<T,N>{
            /// Empty state with N distinct base-10^18 positions. Positions
            /// remain occupied after cancellation until cleared.
            pub const fn new()->Self{Self(Sum::EMPTY,PhantomData)}
            /// Reset the count, sign history and occupied positions.
            pub const fn clear(&mut self){self.0=Sum::EMPTY;}
            /// Accepted term count.
            pub const fn len(&self)->u64{self.0.count}
            /// Whether there are no observations.
            pub const fn is_empty(&self)->bool{self.len()==0}
            /// Merge a partial reduction without rounding it.
            ///
            /// # Errors
            ///
            /// Capacity or count overflow returns [ConversionError::Range] without mutation.
            pub const fn merge<const M:usize>(&mut self,rhs:&$name<T,M>)->Result<(),ConversionError>{
                self.0.merge(&rhs.0)
            }
        }
    }
}
accumulator!(
    /// Exact allocation-free sum for runtime scales, [DotNetDecimal], [Bid256] and [Dpd256].
    /// Set `N` to bound occupied positions. For full decimal256 capacity
    /// use [crate::BorrowedSum].
    ///
    /// ```
    /// use numkit::{Rounding, Scaled128, SparseSum};
    /// let mut total = SparseSum::<Scaled128, 4>::new();
    /// total.push(Scaled128::new(125, 2))?;
    /// total.push(Scaled128::new(1, 3))?;
    /// assert_eq!(total.finish_to(1, Rounding::HalfEven)?.0, Scaled128::new(13, 1));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    SparseSum
);
accumulator!(
    /// Exact allocation-free dot product for runtime scales, [DotNetDecimal], [Bid256] and [Dpd256].
    /// Set `N` to bound occupied positions. For full decimal256 capacity
    /// use [crate::BorrowedDot].
    SparseDot
);

/// IEEE words have an overflow result. Runtime scales can fail instead.
macro_rules! finish {
    ($t:ident) => {
        /// Round once without consuming the state.
        pub const fn finish_round(&self, mode: Rounding) -> ($t, Status) {
            $t::reduction_round(self.0.finish(1, mode), mode)
        }
    };
    ($t:ident, $scale:ty) => {
        /// Round once, preferring the finest input or product scale.
        ///
        /// # Errors
        ///
        /// Rejects an unrepresentable result.
        pub const fn finish_round(&self, mode: Rounding) -> Result<($t, Status), ConversionError> {
            $t::finish_reduction(self.0.finish(1, mode), mode)
        }

        /// Round directly to a requested scale without consuming the state.
        ///
        /// # Errors
        ///
        /// Rejects an unsupported scale or coefficient overflow.
        pub const fn finish_to(
            &self,
            scale: $scale,
            mode: Rounding,
        ) -> Result<($t, Status), ConversionError> {
            let v = self.0.finish(1, mode);
            match $t::at(v, scale, Some(mode)) {
                Ok(x) => Ok((x, crate::reduction::reduction_flags(v, -(scale as i64)))),
                Err(e) => Err(e),
            }
        }
    };
}

/// Bind all supported representations to the same signed column.
macro_rules! methods {
    ($t:ident $(, $scale:ty)?) => {
        impl<const N: usize> SparseSum<$t, N> {
            /// Add a finite term exactly.
            ///
            /// # Errors
            ///
            /// Nonfinite input, count overflow or insufficient positions leave the state unchanged.
            pub const fn push(&mut self, x: $t) -> Result<(), ConversionError> {
                let Some(v) = x.finite_value() else {
                    return Err(ConversionError::NonFinite);
                };
                self.0.push(v)
            }
            finish!($t $(, $scale)?);
            /// Divide by the count before rounding.
            ///
            /// # Errors
            ///
            /// An empty accumulator has no mean.
            pub const fn mean_round(
                &self,
                mode: Rounding,
            ) -> Result<($t, Status), ConversionError> {
                if self.is_empty() {
                    return Err(ConversionError::Invalid);
                }
                $t::finish_reduction(self.0.finish(self.len(), mode), mode)
            }
        }
        impl<const N: usize> SparseDot<$t, N> {
            /// Add a product without intermediate rounding.
            ///
            /// # Errors
            ///
            /// Nonfinite input, count overflow or insufficient positions leave the state unchanged.
            pub const fn add_product(&mut self, x: $t, y: $t) -> Result<(), ConversionError> {
                let (Some(a), Some(b)) = (x.finite_value(), y.finite_value()) else {
                    return Err(ConversionError::NonFinite);
                };
                self.0
                    .push(Value::new(a.neg ^ b.neg, product_256(a.m, b.m), a.e + b.e))
            }
            finish!($t $(, $scale)?);
        }
    };
}
methods!(Bid256);
methods!(Dpd256);
methods!(Compact64, i32);
methods!(Scaled96, i32);
methods!(Scaled128, i32);
methods!(Scaled256, i32);
methods!(DotNetDecimal, u8);
