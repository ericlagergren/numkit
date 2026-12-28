//! Type-II cosine and sine transforms with normalized type-III inverses.

#[cfg(feature = "alloc")]
use alloc::vec::Vec;

use super::FftDirection;
use crate::{Complex, ConversionError, DecimalInterchange, DecimalTrig, Fixed128, PairScalar};

/// Select the real basis. Sine adds only alternating signs and reversal.
#[derive(Clone, Copy)]
enum Basis {
    /// DCT-II and its inverse.
    Cosine,
    /// DST-II and its inverse.
    Sine,
}

impl<T: DecimalInterchange + DecimalTrig + PairScalar> Complex<T> {
    /// Scratch length in complex elements for either direction of the
    /// cosine transform. One row of n elements plus [`Self::fft_scratch_len`].
    ///
    /// # Errors
    ///
    /// Reject zero length, unsupported FFT lengths, size overflow and
    /// lengths whose doubled value does not fit the component exactly.
    pub fn dct_scratch_len(n: usize) -> Result<usize, ConversionError> {
        let (len, _) = Self::trig_layout(n)?;
        Ok(len)
    }

    /// Scratch length in complex elements for either direction of the
    /// sine transform. Identical to [`Self::dct_scratch_len`].
    ///
    /// # Errors
    ///
    /// As for [`Self::dct_scratch_len`].
    pub fn dst_scratch_len(n: usize) -> Result<usize, ConversionError> {
        Self::dct_scratch_len(n)
    }

    /// Transform n real samples with the type-II discrete cosine transform
    /// or its normalized type-III inverse. Forward bin k is
    /// `2 Σⱼ xⱼ cos(π (2j+1)k / (2n))`. The inverse weights the first
    /// bin by 1/(2n) and every other bin by 1/n.
    ///
    /// Operates in place. Uses only the first [`Self::dct_scratch_len`]
    /// elements of scratch, ignoring their initial contents. Rotations,
    /// products and FFT stages round at component precision.
    ///
    /// ```
    /// use numkit::{Bid64, Complex, FftDirection};
    /// let mut signal = [Bid64::ONE; 4];
    /// let mut work = [Complex::new(Bid64::ZERO, Bid64::ZERO); 4];
    /// Complex::try_dct_with_scratch(&mut signal, FftDirection::Forward, &mut work)?;
    /// assert_eq!(signal, [Bid64::try_from(8i64)?, Bid64::ZERO, Bid64::ZERO, Bid64::ZERO]);
    /// Complex::try_dct_with_scratch(&mut signal, FftDirection::Inverse, &mut work)?;
    /// assert_eq!(signal, [Bid64::ONE; 4]);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Checks length, finite samples and scratch before writing either
    /// buffer. Short scratch gives [`ConversionError::Range`]. Arithmetic
    /// failure can change scratch. Every error leaves samples unchanged.
    pub fn try_dct_with_scratch(
        samples: &mut [T],
        direction: FftDirection,
        scratch: &mut [Self],
    ) -> Result<(), ConversionError> {
        Self::trig_transform(samples, direction, Basis::Cosine, scratch)
    }

    /// Transform n real samples with the type-II discrete sine transform
    /// or its normalized type-III inverse. Forward bin k is
    /// `2 Σⱼ xⱼ sin(π (2j+1)(k+1) / (2n))`. The inverse weights the final
    /// bin by 1/(2n) and every other bin by 1/n. The same scratch and
    /// rounding rules apply as for [`Self::try_dct_with_scratch`].
    ///
    /// # Errors
    ///
    /// As for [`Self::try_dct_with_scratch`].
    pub fn try_dst_with_scratch(
        samples: &mut [T],
        direction: FftDirection,
        scratch: &mut [Self],
    ) -> Result<(), ConversionError> {
        Self::trig_transform(samples, direction, Basis::Sine, scratch)
    }

    /// Use [`Self::try_dct_with_scratch`] with internal workspace.
    ///
    /// # Errors
    ///
    /// As for [`Self::try_dct_with_scratch`]. A failed reservation gives
    /// [`ConversionError::Range`] before any sample changes.
    #[cfg(feature = "alloc")]
    pub fn try_dct(samples: &mut [T], direction: FftDirection) -> Result<(), ConversionError> {
        Self::trig_alloc(samples, direction, Basis::Cosine)
    }

    /// Use [`Self::try_dst_with_scratch`] with internal workspace.
    ///
    /// # Errors
    ///
    /// As for [`Self::try_dst_with_scratch`]. A failed reservation gives
    /// [`ConversionError::Range`] before any sample changes.
    #[cfg(feature = "alloc")]
    pub fn try_dst(samples: &mut [T], direction: FftDirection) -> Result<(), ConversionError> {
        Self::trig_alloc(samples, direction, Basis::Sine)
    }

    /// Compute both the complete workspace and the exact phase denominator.
    fn trig_layout(n: usize) -> Result<(usize, T), ConversionError> {
        let len = n
            .checked_add(Self::fft_scratch_len(n)?)
            .ok_or(ConversionError::Range)?;
        core::alloc::Layout::array::<Self>(len).map_err(|_| ConversionError::Range)?;
        let denominator = Self::index(n.checked_mul(2).ok_or(ConversionError::Range)?)?;
        Ok((len, denominator))
    }

    /// Reject nonfinite data before reserving or touching any workspace.
    fn trig_input(samples: &[T]) -> Result<(usize, T), ConversionError> {
        let layout = Self::trig_layout(samples.len())?;
        if !samples.iter().all(|x| x.is_finite()) {
            return Err(ConversionError::NonFinite);
        }
        Ok(layout)
    }

    /// Validate a caller-supplied row and convolution buffer.
    fn trig_transform(
        samples: &mut [T],
        direction: FftDirection,
        basis: Basis,
        scratch: &mut [Self],
    ) -> Result<(), ConversionError> {
        let (len, denominator) = Self::trig_input(samples)?;
        let work = scratch.get_mut(..len).ok_or(ConversionError::Range)?;
        Self::trig_fft(samples, direction, basis, work, denominator)
    }

    /// Validate first, then reserve and initialize the exact scratch length.
    #[cfg(feature = "alloc")]
    fn trig_alloc(
        samples: &mut [T],
        direction: FftDirection,
        basis: Basis,
    ) -> Result<(), ConversionError> {
        let (len, denominator) = Self::trig_input(samples)?;
        let mut work = Vec::new();
        work.try_reserve_exact(len)
            .map_err(|_| ConversionError::Range)?;
        work.resize(len, Self::new(T::ZERO, T::ZERO));
        Self::trig_fft(samples, direction, basis, &mut work, denominator)
    }

    /// Reorder samples into evens followed by reversed odds. For the
    /// sine basis also negate odd samples and reverse coefficient order.
    /// The same permutations are used in reverse after an inverse FFT.
    fn trig_fft(
        samples: &mut [T],
        direction: FftDirection,
        basis: Basis,
        work: &mut [Self],
        denominator: T,
    ) -> Result<(), ConversionError> {
        let n = samples.len();
        let (row, scratch) = work.split_at_mut(n);
        let sign = |j: usize, x: T| {
            if matches!(basis, Basis::Sine) && !j.is_multiple_of(2) {
                -x
            } else {
                x
            }
        };
        let sample_index = |i: usize| {
            if i < n.div_ceil(2) {
                2 * i
            } else {
                2 * (n - i) - 1
            }
        };
        let bin = |k: usize| match basis {
            Basis::Cosine => k,
            Basis::Sine => n - 1 - k,
        };
        match direction {
            FftDirection::Forward => {
                for (i, z) in row.iter_mut().enumerate() {
                    let j = sample_index(i);
                    let x = *samples.get(j).ok_or(ConversionError::Invalid)?;
                    *z = Self::new(sign(j, x), T::ZERO);
                }
                Self::try_fft_with_scratch(row, direction, scratch)?;
                // Twice the real part after rotation by -πk/(2n).
                // Double the weights before the fused product to avoid
                // an unscaled subnormal result rounding away first.
                for (k, z) in row.iter_mut().enumerate() {
                    let w = Self::rotation(k, denominator, direction)?;
                    z.re = T::difference_products(&(w.re + w.re), &z.re, &(w.im + w.im), &z.im);
                    if !z.re.is_finite() {
                        return Err(ConversionError::Range);
                    }
                }
                for (k, z) in row.iter().enumerate() {
                    *samples.get_mut(bin(k)).ok_or(ConversionError::Invalid)? = z.re;
                }
            }
            FftDirection::Inverse => {
                let half = T::try_from_exact(&Fixed128::<1>::from_raw(5))?;
                let coefficient = |k| samples.get(bin(k)).copied().ok_or(ConversionError::Invalid);
                // Undo the rotation. Hermitian symmetry determines the
                // imaginary part of the rotated bin from its partner.
                for (k, z) in row.iter_mut().enumerate() {
                    let re = coefficient(k)?;
                    let im = if k == 0 {
                        T::ZERO
                    } else {
                        -coefficient(n - k)?
                    };
                    let w = Self::rotation(k, denominator, direction)?;
                    *z = Self::new(w.re * half, w.im * half) * Self::new(re, im);
                    if !z.finite_sample() {
                        return Err(ConversionError::Range);
                    }
                }
                Self::try_fft_with_scratch(row, direction, scratch)?;
                for (i, z) in row.iter().enumerate() {
                    let j = sample_index(i);
                    *samples.get_mut(j).ok_or(ConversionError::Invalid)? = sign(j, z.re);
                }
            }
        }
        Ok(())
    }
}
