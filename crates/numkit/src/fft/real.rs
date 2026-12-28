//! Store the nonredundant bins of a real transform.

use super::FftDirection;
use crate::{Complex, ConversionError, DecimalInterchange, DecimalTrig, PairScalar};

impl<T: DecimalInterchange + DecimalTrig + PairScalar> Complex<T> {
    /// Number of complex scratch elements for a real transform of length N
    /// in either direction. Both directions compute the full complex FFT,
    /// using N elements plus the space from [`Self::fft_scratch_len`].
    ///
    /// # Errors
    ///
    /// Reject an unsupported FFT length or overflow of the combined
    /// buffer size in elements or bytes.
    pub fn real_fft_scratch_len(n: usize) -> Result<usize, ConversionError> {
        let len = n
            .checked_add(Self::fft_scratch_len(n)?)
            .ok_or(ConversionError::Range)?;
        core::alloc::Layout::array::<Self>(len).map_err(|_| ConversionError::Range)?;
        Ok(len)
    }

    /// Compute the unscaled forward DFT of N real samples. Supply exactly
    /// floor(N/2) + 1 bins in order from DC through frequency floor(N/2).
    /// The DC bin and the even-length Nyquist bin have imaginary part +0.
    /// For odd lengths, the final bin may have a nonzero imaginary part.
    ///
    /// Only the prefix from [`Self::real_fft_scratch_len`] is used.
    /// This has the same rounding and range limitations as a full
    /// [`Self::try_fft_with_scratch`].
    ///
    /// ```
    /// use numkit::{Bid64, Complex};
    /// let z = Complex::new(Bid64::ZERO, Bid64::ZERO);
    /// let samples = [Bid64::ONE, Bid64::ZERO, -Bid64::ONE, Bid64::ZERO];
    /// let mut bins = [z; 3];
    /// let mut work = [z; 4];
    /// Complex::try_rfft_with_scratch(&samples, &mut bins, &mut work)?;
    /// assert_eq!(bins, [z, Complex::new(Bid64::ONE + Bid64::ONE, Bid64::ZERO), z]);
    /// let mut restored = [Bid64::ZERO; 4];
    /// Complex::try_irfft_with_scratch(&bins, &mut restored, &mut work)?;
    /// assert_eq!(restored, samples);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Reject invalid lengths, short scratch and nonfinite input before
    /// mutation. A transform error can change scratch. Output bins are
    /// unchanged on every error.
    pub fn try_rfft_with_scratch(
        samples: &[T],
        bins: &mut [Self],
        scratch: &mut [Self],
    ) -> Result<(), ConversionError> {
        let len = Self::forward_storage(samples, bins.len())?;
        let work = scratch.get_mut(..len).ok_or(ConversionError::Range)?;
        Self::real_forward(samples, bins, work)
    }

    /// Invert the compact spectrum produced by [`Self::try_rfft_with_scratch`].
    /// The output length N distinguishes even and odd transforms with the same
    /// bin count. Supply exactly floor(N/2) + 1 bins. DC and the even-length
    /// Nyquist bin must have zero imaginary parts of either sign.
    ///
    /// Fill the missing bins by conjugate symmetry, apply the normalized
    /// inverse (1/N), and discard any imaginary roundoff. Only the prefix
    /// from [`Self::real_fft_scratch_len`] is used.
    ///
    /// # Errors
    ///
    /// Reject invalid lengths, short scratch, nonfinite bins and invalid
    /// self-conjugate bins before mutation. A transform error can change
    /// scratch. Output samples are unchanged on every error.
    pub fn try_irfft_with_scratch(
        bins: &[Self],
        samples: &mut [T],
        scratch: &mut [Self],
    ) -> Result<(), ConversionError> {
        let len = Self::inverse_storage(bins, samples.len())?;
        let work = scratch.get_mut(..len).ok_or(ConversionError::Range)?;
        Self::real_inverse(bins, samples, work)
    }

    /// As [`Self::try_rfft_with_scratch`], allocating only its workspace.
    ///
    /// # Errors
    ///
    /// As for the scratch method. Reservation failure gives
    /// [`ConversionError::Range`] before output mutation.
    #[cfg(feature = "alloc")]
    pub fn try_rfft(samples: &[T], bins: &mut [Self]) -> Result<(), ConversionError> {
        let len = Self::forward_storage(samples, bins.len())?;
        Self::real_forward(samples, bins, &mut Self::fft_buffer(len)?)
    }

    /// As [`Self::try_irfft_with_scratch`], allocating only its workspace.
    ///
    /// # Errors
    ///
    /// As for the scratch method. Reservation failure gives
    /// [`ConversionError::Range`] before output mutation.
    #[cfg(feature = "alloc")]
    pub fn try_irfft(bins: &[Self], samples: &mut [T]) -> Result<(), ConversionError> {
        let len = Self::inverse_storage(bins, samples.len())?;
        Self::real_inverse(bins, samples, &mut Self::fft_buffer(len)?)
    }

    /// Check the exact number of independent bins before accessing them.
    fn real_storage(n: usize, bins: usize) -> Result<usize, ConversionError> {
        if bins != n / 2 + 1 {
            return Err(ConversionError::Invalid);
        }
        Self::real_fft_scratch_len(n)
    }

    /// Validate samples before reserving or changing scratch.
    fn forward_storage(samples: &[T], bins: usize) -> Result<usize, ConversionError> {
        let len = Self::real_storage(samples.len(), bins)?;
        if !samples.iter().all(|x| x.is_finite()) {
            return Err(ConversionError::NonFinite);
        }
        Ok(len)
    }

    /// A self-conjugate bin must be real, including when N = 1 or 2.
    fn inverse_storage(bins: &[Self], n: usize) -> Result<usize, ConversionError> {
        let len = Self::real_storage(n, bins.len())?;
        if !bins.iter().all(Self::finite_sample) {
            return Err(ConversionError::NonFinite);
        }
        if bins.first().is_some_and(|z| !z.im.is_zero())
            || (n.is_multiple_of(2) && bins.last().is_some_and(|z| !z.im.is_zero()))
        {
            return Err(ConversionError::Invalid);
        }
        Ok(len)
    }

    /// Project to the requested positive-frequency half only after success.
    fn real_forward(
        samples: &[T],
        bins: &mut [Self],
        work: &mut [Self],
    ) -> Result<(), ConversionError> {
        let n = samples.len();
        let (data, scratch) = work.split_at_mut(n);
        for (z, &x) in data.iter_mut().zip(samples) {
            *z = Self::new(x, T::ZERO);
        }
        Self::try_fft_with_scratch(data, FftDirection::Forward, scratch)?;
        for (k, (bin, &z)) in bins.iter_mut().zip(data.iter()).enumerate() {
            *bin = if k == 0 || 2 * k == n {
                Self::new(z.re, T::ZERO)
            } else {
                z
            };
        }
        Ok(())
    }

    /// Reverse the missing suffix so it pairs with bins starting at one.
    /// Its length excludes Nyquist for even N and includes the last bin
    /// for odd N.
    fn real_inverse(
        bins: &[Self],
        samples: &mut [T],
        work: &mut [Self],
    ) -> Result<(), ConversionError> {
        let (data, scratch) = work.split_at_mut(samples.len());
        let (given, missing) = data.split_at_mut(bins.len());
        given.copy_from_slice(bins);
        for (z, &bin) in missing.iter_mut().rev().zip(bins.iter().skip(1)) {
            *z = bin.conj();
        }
        Self::try_fft_with_scratch(data, FftDirection::Inverse, scratch)?;
        for (x, z) in samples.iter_mut().zip(data) {
            *x = z.re;
        }
        Ok(())
    }
}
