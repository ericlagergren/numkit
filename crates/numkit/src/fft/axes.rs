//! Separable multidimensional transforms in row-major order.

#[cfg(feature = "alloc")]
use alloc::vec::Vec;
use core::alloc::Layout;

use super::FftDirection;
use crate::{Complex, ConversionError, DecimalInterchange, DecimalTrig, PairScalar};

impl<T: DecimalInterchange + DecimalTrig + PairScalar> Complex<T> {
    /// Scratch elements for a complex FFT on a row-major grid. For
    /// each nontrivial axis of length n, take [`Self::fft_scratch_len`]
    /// plus n elements if the axis is strided. The maximum of these
    /// requirements suffices. A single point needs no scratch.
    ///
    /// # Errors
    ///
    /// Reject an empty shape or a zero axis with [`ConversionError::Invalid`].
    /// Reject shape or byte-size overflow and any length unsupported by
    /// [`Self::fft_scratch_len`] in the selected decimal format.
    pub fn fftn_scratch_len(shape: &[usize]) -> Result<usize, ConversionError> {
        Ok(Self::fftn_layout(shape)?.1)
    }

    /// Transform a row-major grid in place. The final axis varies
    /// fastest. Transform each axis once from last to first, using
    /// [`Self::try_fft_with_scratch`]. The inverse includes normalization
    /// by each axis length, giving an overall factor of 1/N for N samples.
    /// Each stage rounds in the component format.
    ///
    /// The old scratch contents are ignored. Only the prefix given by
    /// [`Self::fftn_scratch_len`] can change.
    ///
    /// ```
    /// use numkit::{Bid64, Complex, FftDirection};
    /// let zero = Complex::new(Bid64::ZERO, Bid64::ZERO);
    /// let one = Complex::new(Bid64::ONE, Bid64::ZERO);
    /// let mut image = [zero; 8];
    /// image[0] = one;
    /// let mut work = [zero; 2];
    /// Complex::try_fftn_with_scratch(&mut image, &[2,4], FftDirection::Forward, &mut work)?;
    /// assert_eq!(image, [one; 8]);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Before mutation, check the shape as for [`Self::fftn_scratch_len`],
    /// a matching sample count, finite components and sufficient scratch.
    /// Insufficient scratch gives [`ConversionError::Range`]. Arithmetic
    /// failure during a transform can leave partial results in both buffers.
    pub fn try_fftn_with_scratch(
        samples: &mut [Self],
        shape: &[usize],
        direction: FftDirection,
        scratch: &mut [Self],
    ) -> Result<(), ConversionError> {
        let len = Self::fftn_input(samples, shape)?;
        let work = scratch.get_mut(..len).ok_or(ConversionError::Range)?;
        Self::fftn_axes(samples, shape, direction, work)
    }

    /// Transform a row-major grid in place with an internally allocated
    /// workspace of [`Self::fftn_scratch_len`] complex elements.
    ///
    /// # Errors
    ///
    /// As [`Self::try_fftn_with_scratch`]. Failure to reserve the workspace
    /// gives [`ConversionError::Range`] before changing any sample.
    #[cfg(feature = "alloc")]
    pub fn try_fftn(
        samples: &mut [Self],
        shape: &[usize],
        direction: FftDirection,
    ) -> Result<(), ConversionError> {
        let len = Self::fftn_input(samples, shape)?;
        let mut scratch = Vec::new();
        scratch
            .try_reserve_exact(len)
            .map_err(|_| ConversionError::Range)?;
        scratch.resize(len, Self::new(T::ZERO, T::ZERO));
        Self::fftn_axes(samples, shape, direction, &mut scratch)
    }

    /// Return the total number of samples and the maximum axis workspace.
    fn fftn_layout(shape: &[usize]) -> Result<(usize, usize), ConversionError> {
        if shape.is_empty() || shape.contains(&0) {
            return Err(ConversionError::Invalid);
        }
        let total = shape.iter().try_fold(1usize, |total, &n| {
            total.checked_mul(n).ok_or(ConversionError::Range)
        })?;
        Layout::array::<Self>(total).map_err(|_| ConversionError::Range)?;
        let mut work = 0;
        let mut contiguous = true;
        for &n in shape.iter().rev() {
            if n > 1 {
                let lane = if contiguous { 0 } else { n };
                let len = Self::fft_scratch_len(n)?
                    .checked_add(lane)
                    .ok_or(ConversionError::Range)?;
                work = work.max(len);
                contiguous = false;
            }
        }
        Layout::array::<Self>(work).map_err(|_| ConversionError::Range)?;
        Ok((total, work))
    }

    /// Validate the entire grid before overwriting or reserving scratch.
    fn fftn_input(samples: &[Self], shape: &[usize]) -> Result<usize, ConversionError> {
        let (total, len) = Self::fftn_layout(shape)?;
        if samples.len() != total {
            return Err(ConversionError::Invalid);
        }
        if !samples.iter().all(Self::finite_sample) {
            return Err(ConversionError::NonFinite);
        }
        Ok(len)
    }

    /// At each step stride is the product of the following axis lengths.
    /// The checked shape guarantees exact blocks of n * stride elements.
    fn fftn_axes(
        samples: &mut [Self],
        shape: &[usize],
        direction: FftDirection,
        work: &mut [Self],
    ) -> Result<(), ConversionError> {
        let mut stride = 1;
        for &n in shape.iter().rev() {
            if n == 1 {
                continue;
            }
            if stride == 1 {
                for row in samples.chunks_exact_mut(n) {
                    Self::try_fft_with_scratch(row, direction, work)?;
                }
            } else {
                let (lane, scratch) = work.split_at_mut(n);
                for block in samples.chunks_exact_mut(n * stride) {
                    for column in 0..stride {
                        // The n entries at offsets column + j*stride
                        // are disjoint from every other column.
                        let data = block.get_mut(column..).ok_or(ConversionError::Invalid)?;
                        for (x, y) in lane.iter_mut().zip(data.iter().step_by(stride)) {
                            *x = *y;
                        }
                        Self::try_fft_with_scratch(lane, direction, scratch)?;
                        for (y, x) in data.iter_mut().step_by(stride).zip(lane.iter()) {
                            *y = *x;
                        }
                    }
                }
            }
            stride *= n;
        }
        Ok(())
    }
}
