//! Parallel accumulation with a bounded window of exact per-entry
//! results. A caller's finalizer runs serially in logical output order.

use numkit::{ConversionError, Rational};

use crate::{CheckedGemm, CheckedMatMul, DotElement, Error};

/// Matrix products across independent output entries on the current
/// Rayon pool. Available for ndarray, nalgebra and faer with `rayon`.
pub trait ParallelMatMul<Rhs, U>: CheckedMatMul<Rhs, U> {
    /// Like [`CheckedMatMul::checked_matmul`], accumulating each dot
    /// product in increasing inner-index order. Workers may evaluate
    /// entries beyond the first failure, so custom accumulators should
    /// avoid observable side effects. Only the calling thread runs
    /// `finish`, once per successful entry in logical order up to and
    /// including any failing finalization.
    ///
    /// # Errors
    ///
    /// Check shapes and result capacity before arithmetic. Return the
    /// first failing output index in serial order. A window allocation
    /// failure returns [`Error::Shape`]. No partial matrix is returned.
    fn par_checked_matmul(
        &self,
        rhs: &Rhs,
        finish: impl FnMut(<Self::Item as DotElement>::Accumulator) -> Result<U, ConversionError>,
    ) -> Result<Self::Output, Error>;
}

/// Parallel scaled products for ndarray and nalgebra with `rayon`.
pub trait ParallelGemm<Rhs, Addend, U>: CheckedGemm<Rhs, Addend, U> {
    /// Like [`CheckedGemm::checked_gemm`], evaluating αAB + βC as exact
    /// ratios. Each entry uses increasing inner-index order. Custom
    /// scalar conversions may run ahead of a failed entry. Finalization
    /// runs serially on the calling thread in logical output order.
    ///
    /// # Errors
    ///
    /// Check shapes and result capacity before arithmetic. Return the
    /// first failing index, preserving earlier finalizations. A window
    /// allocation failure returns [`Error::Shape`]. No partial result
    /// is returned.
    fn par_checked_gemm(
        &self,
        alpha: &Rational,
        rhs: &Rhs,
        beta: &Rational,
        c: &Addend,
        finish: impl FnMut(Rational) -> Result<U, ConversionError>,
    ) -> Result<Self::Output, Error>;
}

// Rayon's indexed collection keeps the logical order, including errors.
// Capacity is reserved once before any scalar work or finalizer. Limit
// inline state storage to 1 MiB, allowing at least one large accumulator.
#[cfg(any(feature = "ndarray", feature = "nalgebra", feature = "faer"))]
pub(super) fn entries<A: Send>(
    len: usize,
    shape: impl FnOnce() -> Error,
    entry: impl Fn(usize) -> Result<A, ConversionError> + Sync,
    mut emit: impl FnMut(usize, A) -> Result<(), ConversionError>,
) -> Result<(), Error> {
    use rayon::iter::{IndexedParallelIterator, IntoParallelIterator, ParallelIterator};

    if len == 0 {
        return Ok(());
    }
    let bytes = size_of::<Result<A, ConversionError>>().max(1);
    let window = len.min(((1 << 20) / bytes).clamp(1, 256));
    let mut results = Vec::new();
    results.try_reserve_exact(window).map_err(|_| shape())?;
    for start in (0..len).step_by(window) {
        let end = len.min(start + window);
        (start..end)
            .into_par_iter()
            .map(&entry)
            .collect_into_vec(&mut results);
        for (offset, result) in results.drain(..).enumerate() {
            let index = start + offset;
            result
                .and_then(|a| emit(index, a))
                .map_err(|source| Error::Element { index, source })?;
        }
    }
    Ok(())
}

#[cfg(any(feature = "ndarray", feature = "nalgebra", feature = "faer"))]
pub(super) fn dot<'a, T: DotElement + 'a>(
    pairs: impl Iterator<Item = (&'a T, &'a T)>,
) -> Result<T::Accumulator, ConversionError> {
    let mut state = T::Accumulator::default();
    for (a, b) in pairs {
        T::add_product(&mut state, a, b)?;
    }
    Ok(state)
}
