//! Parallel batches over the same kernels as the scalar crate.

use core::ops::Range;

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128,
    Dpd256, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric, NumericPrecision, Rounding,
    Scaled96, Scaled128, Scaled256, Status, batch::BatchError,
};
use rayon::{
    iter::{IndexedParallelIterator, ParallelIterator},
    slice::ParallelSliceMut,
};

use crate::{Error, paired_len};

/// Elementwise arithmetic on slices of the 21 bounded decimal formats.
///
/// Each chunk runs the corresponding [`numkit::batch`] kernel. BID and
/// DPD write (value, flags) for every row, including exceptional values.
/// Checked formats write the successful prefix. The first failing row
/// and everything after it retain their original contents, regardless
/// of scheduling. The index in [`Error::Element`] is relative to the
/// full input.
///
/// All lengths must match. Validation checks the right operand, addend
/// if present and destination in that order, then rejects a zero chunk
/// size. Validation errors never modify the destination. Empty inputs
/// with a positive chunk size are valid.
pub trait ParallelBatch {
    /// Decimal format shared by all inputs.
    type Item;
    /// `(Item, Status)` for BID and DPD, otherwise `Item`.
    type Output;

    /// Multiply corresponding rows with the supplied rounding mode.
    ///
    /// # Errors
    ///
    /// Returns a length, chunk size or checked row error.
    fn par_batch_mul(
        &self,
        rhs: &[Self::Item],
        out: &mut [Self::Output],
        mode: Rounding,
        chunk_size: usize,
    ) -> Result<(), Error>;

    /// Divide each row by its corresponding right operand.
    ///
    /// # Errors
    ///
    /// Returns a length, chunk size or checked row error.
    fn par_batch_div(
        &self,
        rhs: &[Self::Item],
        out: &mut [Self::Output],
        mode: Rounding,
        chunk_size: usize,
    ) -> Result<(), Error>;

    /// Evaluate `self[i] * rhs[i] + addend[i]` with a single rounding.
    ///
    /// # Errors
    ///
    /// Returns a length, chunk size or checked row error.
    fn par_batch_mul_add(
        &self,
        rhs: &[Self::Item],
        addend: &[Self::Item],
        out: &mut [Self::Output],
        mode: Rounding,
        chunk_size: usize,
    ) -> Result<(), Error>;
}

fn run<T: Copy + Send, const CHECKED: bool>(
    len: usize,
    out: &mut [T],
    chunk_size: usize,
    kernel: impl Fn(Range<usize>, &mut [T]) -> Result<(), BatchError> + Sync,
) -> Result<(), Error> {
    paired_len(len, out.len())?;
    if chunk_size == 0 {
        return Err(Error::ZeroChunkSize);
    }
    let chunk = |start: usize, dst: &mut [T]| {
        kernel(start..start + dst.len(), dst).map_err(|err| match err {
            BatchError::Row { index, error } => Error::Element {
                index: start + index,
                source: error,
            },
            // All input slices use the same range, sized from dst.
            BatchError::Length => unreachable!("prevalidated batch lengths"),
        })
    };
    if len <= chunk_size {
        return chunk(0, out);
    }

    // find_map_first completes every earlier chunk before returning an
    // error. Later chunks may already have written their output.
    let parallel = |base: usize, rows: &mut [T]| {
        rows.par_chunks_mut(chunk_size)
            .enumerate()
            .find_map_first(|(i, dst)| chunk(base + i * chunk_size, dst).err())
            .map_or(Ok(()), Err)
    };
    if !CHECKED {
        // Exceptional results are data, so there are no row errors.
        return parallel(0, out);
    }

    // Bound the speculative writes to two chunks per worker. Reuse a
    // single buffer. Every committed element has been overwritten by
    // the kernel, even in a partially successful chunk.
    let width = len.min(chunk_size.saturating_mul(2 * rayon::current_num_threads()));
    let mut scratch = vec![out[0]; width];
    for (i, rows) in out.chunks_mut(width).enumerate() {
        let start = i * width;
        let result = parallel(start, &mut scratch[..rows.len()]);
        let count = match &result {
            Ok(()) => rows.len(),
            Err(Error::Element { index, .. }) => *index - start,
            Err(_) => 0,
        };
        rows[..count].copy_from_slice(&scratch[..count]);
        result?;
    }
    Ok(())
}

macro_rules! batches {
    ($output:ty, $checked:literal, $mul:ident, $div:ident, $fma:ident;
     $($t:ident $(<$($s:ident),+>)? $(where $p:ident)?),+ $(,)?) => {$(
        impl$(<$(const $s:i16),+>)? ParallelBatch for [$t$(<$($s),+>)?]
        $(where (): NumericPrecision<$p>)? {
            type Item = $t$(<$($s),+>)?;
            type Output = $output;

            fn par_batch_mul(&self, rhs: &[Self::Item], out: &mut [Self::Output],
                mode: Rounding, chunk_size: usize) -> Result<(), Error> {
                paired_len(self.len(), rhs.len())?;
                run::<_, $checked>(self.len(), out, chunk_size, |r, dst| {
                    Self::Item::$mul(&self[r.clone()], &rhs[r], dst, mode)
                })
            }

            fn par_batch_div(&self, rhs: &[Self::Item], out: &mut [Self::Output],
                mode: Rounding, chunk_size: usize) -> Result<(), Error> {
                paired_len(self.len(), rhs.len())?;
                run::<_, $checked>(self.len(), out, chunk_size, |r, dst| {
                    Self::Item::$div(&self[r.clone()], &rhs[r], dst, mode)
                })
            }

            fn par_batch_mul_add(&self, rhs: &[Self::Item], addend: &[Self::Item],
                out: &mut [Self::Output], mode: Rounding, chunk_size: usize) -> Result<(), Error> {
                paired_len(self.len(), rhs.len())?;
                paired_len(self.len(), addend.len())?;
                run::<_, $checked>(self.len(), out, chunk_size, |r, dst| {
                    Self::Item::$fma(&self[r.clone()], &rhs[r.clone()], &addend[r], dst, mode)
                })
            }
        }
    )+};
}

batches!(
    (Self::Item, Status), false, batch_mul_round, batch_div_round, batch_mul_add_round;
    Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
);
batches!(
    Self::Item, true, batch_mul, batch_div, batch_mul_add;
    Fixed32<S>, Fixed64<S>, Fixed96<S>, Fixed128<S>, Fixed256<S>, Numeric<P, S> where P,
    Compact64, Scaled96, Scaled128, Scaled256, DotNetDecimal,
);
