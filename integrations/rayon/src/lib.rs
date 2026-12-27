#![doc = include_str!("../README.md")]

use core::fmt;

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, Decimal, DecimalDot,
    DecimalSum, DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, ExactDot, ExactSum, Fixed32,
    Fixed64, Fixed96, Fixed128, Fixed256, Numeric, NumericPrecision, Rational, Rational32,
    Rational64, Rational128, Rational256, RationalDot, RationalSum, Scaled96, Scaled128, Scaled256,
    SparseDot, SparseSum,
};
use rayon::iter::{IndexedParallelIterator, IntoParallelIterator, ParallelIterator};

/// A shape, partition or accumulator failure. No partial result is returned.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Error {
    /// Dot product operands must have equal lengths.
    Length {
        /// Number of left elements.
        left: usize,
        /// Number of right elements.
        right: usize,
    },
    /// A chunk must hold at least one element.
    ZeroChunkSize,
    /// The first failed scalar update in input order.
    Element {
        /// Zero-based element or pair index.
        index: usize,
        /// Nonfinite input or exceeded accumulator limit.
        source: ConversionError,
    },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Length { left, right } => write!(f, "length mismatch {left} and {right}"),
            Self::ZeroChunkSize => f.write_str("chunk size must be positive"),
            Self::Element { index, source } => write!(f, "{source} at element {index}"),
        }
    }
}

impl core::error::Error for Error {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Element { source, .. } => Some(source),
            _ => None,
        }
    }
}

/// Parallel exact reductions over slices, using the current Rayon pool.
///
/// Each logical chunk contains up to `chunk_size` consecutive entries.
/// The result is the original numkit accumulator, ready for further
/// updates, merging or a single final rounding.
pub trait ParallelReduce {
    /// Slice element type.
    type Item;
    /// Exact sum accumulator for this element type.
    type Sum;
    /// Exact dot product accumulator for this element type.
    type Dot;

    /// Sum the elements. An empty slice gives an empty accumulator.
    ///
    /// # Errors
    ///
    /// Rejects zero chunk size, nonfinite elements and accumulator limits.
    fn par_exact_sum(&self, chunk_size: usize) -> Result<Self::Sum, Error>;

    /// Sum the unrounded products of corresponding elements. Two empty
    /// slices give an empty accumulator.
    ///
    /// # Errors
    ///
    /// Checks lengths first, then rejects zero chunk size, nonfinite
    /// elements and accumulator limits.
    fn par_exact_dot(&self, rhs: &[Self::Item], chunk_size: usize) -> Result<Self::Dot, Error>;
}

fn reduce<A: Default + Send>(
    len: usize,
    chunk_size: usize,
    push: impl Fn(&mut A, usize) -> Result<(), ConversionError> + Sync,
    merge: fn(&mut A, &A) -> Result<(), ConversionError>,
) -> Result<A, Error> {
    if chunk_size == 0 {
        return Err(Error::ZeroChunkSize);
    }
    let fill = |state: &mut A, chunk: usize| {
        let start = chunk * chunk_size;
        let end = len.min(start.saturating_add(chunk_size));
        for index in start..end {
            push(state, index).map_err(|source| Error::Element { index, source })?;
        }
        Ok(())
    };
    let mut total = A::default();
    if len <= chunk_size {
        fill(&mut total, 0)?;
        return Ok(total);
    }

    // Bound live partials independently of the slice length. Indexed
    // collection preserves logical order even when workers finish out of order.
    let chunks = len.div_ceil(chunk_size);
    let batch = 2 * rayon::current_num_threads();
    let mut partials = Vec::new();
    for first in (0..chunks).step_by(batch) {
        let end = chunks.min(first.saturating_add(batch));
        (first..end)
            .into_par_iter()
            .map(|chunk| {
                let mut partial = A::default();
                fill(&mut partial, chunk).map(|()| partial)
            })
            .collect_into_vec(&mut partials);
        for (chunk, partial) in (first..end).zip(partials.drain(..)) {
            if chunk == 0 {
                total = partial?;
                continue;
            }
            if let Ok(part) = partial
                && merge(&mut total, &part).is_ok()
            {
                continue;
            }
            // Merges leave the receiver untouched on failure. An earlier
            // chunk can put a limit within reach before a local failure,
            // so replay against the prefix for the exact error and index.
            fill(&mut total, chunk)?;
        }
    }
    Ok(total)
}

macro_rules! operand {
    (copy, $x:expr) => {
        $x
    };
    (borrow, $x:expr) => {
        &$x
    };
    (widen, $x:expr) => {
        &Rational::from($x)
    };
}

macro_rules! slices {
    ($load:ident, $sum:ty, $dot:ty; $($t:ident $(<$($s:ident),+>)? $(where $p:ident)?),+ $(,)?) => {$(
        impl$(<$(const $s:i16),+>)? ParallelReduce for [$t$(<$($s),+>)?]
        $(where (): NumericPrecision<$p>)? {
            type Item = $t$(<$($s),+>)?;
            type Sum = $sum;
            type Dot = $dot;

            fn par_exact_sum(&self, chunk_size: usize) -> Result<Self::Sum, Error> {
                reduce(
                    self.len(),
                    chunk_size,
                    |sum: &mut Self::Sum, i| sum.push(operand!($load, self[i])),
                    Self::Sum::merge,
                )
            }

            fn par_exact_dot(&self, rhs: &[Self::Item], chunk_size: usize) -> Result<Self::Dot, Error> {
                if self.len() != rhs.len() {
                    return Err(Error::Length { left: self.len(), right: rhs.len() });
                }
                reduce(
                    self.len(),
                    chunk_size,
                    |dot: &mut Self::Dot, i| dot.add_product(operand!($load, self[i]), operand!($load, rhs[i])),
                    Self::Dot::merge,
                )
            }
        }
    )+};
}

slices!(
    copy, ExactSum<Self::Item>, ExactDot<Self::Item>;
    Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
    Fixed32<S>, Fixed64<S>, Fixed96<S>, Fixed128<S>, Fixed256<S>, Numeric<P, S> where P,
);
slices!(
    copy, SparseSum<Self::Item>, SparseDot<Self::Item>;
    Compact64, Scaled96, Scaled128, Scaled256, DotNetDecimal,
);
slices!(borrow, DecimalSum, DecimalDot; Decimal);
slices!(borrow, RationalSum, RationalDot; Rational);
slices!(widen, RationalSum, RationalDot; Rational32, Rational64, Rational128, Rational256);
