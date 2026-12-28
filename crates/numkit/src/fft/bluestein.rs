//! Linear convolutions and non-power-of-two DFTs by zero-padded cyclic convolution.

#[cfg(feature = "alloc")]
use alloc::vec::Vec;

use super::FftDirection;
use crate::{Complex, ConversionError, DecimalInterchange, DecimalTrig, PairScalar};

impl<T: DecimalInterchange + DecimalTrig + PairScalar> Complex<T> {
    /// Required number of complex scratch elements for
    /// [`Self::try_fft_with_scratch`]. Power-of-two lengths need no scratch.
    /// Otherwise let M be the smallest power of two at least 2N − 1.
    /// The two convolution buffers occupy 2M complex elements.
    ///
    /// # Errors
    ///
    /// A zero length gives [`ConversionError::Invalid`]. Reject length
    /// or byte-size overflow, and a radix-two length that the component
    /// format cannot represent exactly.
    pub fn fft_scratch_len(n: usize) -> Result<usize, ConversionError> {
        if n == 0 {
            return Err(ConversionError::Invalid);
        }
        if n.is_power_of_two() {
            let _ = Self::index(n)?;
            return Ok(0);
        }
        let m = n
            .checked_mul(2)
            .and_then(|twice| (twice - 1).checked_next_power_of_two())
            .ok_or(ConversionError::Range)?;
        let len = m.checked_mul(2).ok_or(ConversionError::Range)?;
        core::alloc::Layout::array::<Self>(len).map_err(|_| ConversionError::Range)?;
        // A power of two has no trailing decimal zeroes. Exact M
        // guarantees exact N and every smaller phase index as well.
        let _ = Self::index(m)?;
        Ok(len)
    }

    /// Transform any supported positive length with caller-owned storage.
    /// Uses the sign and normalization of [`Self::try_fft`]. For powers of
    /// two this delegates directly to that method and ignores scratch.
    /// Other lengths use Bluestein's algorithm with O(N log N) scalar
    /// work and the prefix specified by [`Self::fft_scratch_len`]. Previous
    /// scratch contents are ignored. The suffix is always untouched.
    ///
    /// Each rotation, product and butterfly rounds in the component
    /// format. The convolution can overflow even for a finite DFT.
    ///
    /// ```
    /// use numkit::{Bid64, Complex, FftDirection};
    /// let zero = Complex::new(Bid64::ZERO, Bid64::ZERO);
    /// let mut data = [zero; 3];
    /// let mut scratch = [zero; 16];
    /// assert_eq!(Complex::<Bid64>::fft_scratch_len(3)?, scratch.len());
    /// Complex::try_fft_with_scratch(&mut data, FftDirection::Forward, &mut scratch)?;
    /// assert_eq!(data, [zero; 3]);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Reject invalid lengths, nonfinite input and short scratch before
    /// mutation. Short scratch gives [`ConversionError::Range`]. An arithmetic
    /// failure can leave partial output for powers of two. For other lengths
    /// it can change the scratch prefix but leaves the samples untouched.
    pub fn try_fft_with_scratch(
        samples: &mut [Self],
        direction: FftDirection,
        scratch: &mut [Self],
    ) -> Result<(), ConversionError> {
        if samples.len().is_power_of_two() {
            return Self::try_fft(samples, direction);
        }
        let len = Self::convolution_storage(samples)?;
        let work = scratch.get_mut(..len).ok_or(ConversionError::Range)?;
        work.fill(Self::new(T::ZERO, T::ZERO));
        Self::bluestein(samples, direction, work)
    }

    /// Transform any supported positive length, allocating the scratch
    /// space reported by [`Self::fft_scratch_len`] for non-powers of two.
    /// Power-of-two inputs take the in-place [`Self::try_fft`] path.
    ///
    /// # Errors
    ///
    /// As [`Self::try_fft_with_scratch`]. Failure to reserve the workspace
    /// gives [`ConversionError::Range`] before any samples change.
    #[cfg(feature = "alloc")]
    pub fn try_fft_any(
        samples: &mut [Self],
        direction: FftDirection,
    ) -> Result<(), ConversionError> {
        if samples.len().is_power_of_two() {
            return Self::try_fft(samples, direction);
        }
        let len = Self::convolution_storage(samples)?;
        let mut work = Vec::new();
        work.try_reserve_exact(len)
            .map_err(|_| ConversionError::Range)?;
        work.resize(len, Self::new(T::ZERO, T::ZERO));
        Self::bluestein(samples, direction, &mut work)
    }

    /// Validate before reserving or overwriting storage.
    fn convolution_storage(samples: &[Self]) -> Result<usize, ConversionError> {
        let len = Self::fft_scratch_len(samples.len())?;
        if !samples.iter().all(Self::finite_sample) {
            return Err(ConversionError::NonFinite);
        }
        Ok(len)
    }

    /// exp(±πi k²/N). Reduce the integer square modulo 2N first, then
    /// reflect into [0, 1/2] turns of π to avoid large arguments.
    fn chirp(
        k: usize,
        n: usize,
        denominator: T,
        direction: FftDirection,
    ) -> Result<Self, ConversionError> {
        // k is a slice index, at most 64 bits. Preflight checked 2N.
        let phase = ((k as u128 * k as u128) % (2 * n) as u128) as usize;
        let r = phase % n;
        let mut z = Self::rotation(r.min(n - r), denominator, direction)?;
        if r > n / 2 {
            z.re = -z.re;
        }
        Ok(if phase >= n { -z } else { z })
    }

    /// Reject arithmetic overflow before a product enters another stage.
    fn fft_product(a: Self, b: Self) -> Result<Self, ConversionError> {
        let z = a * b;
        z.finite_sample().then_some(z).ok_or(ConversionError::Range)
    }

    /// Number of complex scratch elements for a full linear convolution
    /// of two nonempty sequences of lengths n and m. Requires 2M, where
    /// M is the smallest power of two at least n + m − 1.
    ///
    /// # Errors
    ///
    /// Empty inputs give [`ConversionError::Invalid`]. Reject overflow
    /// in the output length, padded length or workspace layout and a
    /// padded length that does not fit the component exactly.
    pub fn convolution_scratch_len(n: usize, m: usize) -> Result<usize, ConversionError> {
        Ok(Self::linear_layout(n, m)?.1)
    }

    /// Compute the full linear convolution of two sequences. Output k
    /// is the sum of `a[i] * b[j]` over all valid i + j = k. Supply
    /// exactly a.len() + b.len() − 1 output elements. A pair of padded
    /// forward FFTs, pointwise products and a normalized inverse FFT
    /// give approximate results. Intermediate overflow can occur even
    /// if the exact output would fit.
    ///
    /// Uses the first [`Self::convolution_scratch_len`] elements of
    /// scratch. Previous contents are ignored. The suffix is untouched.
    ///
    /// ```
    /// use numkit::{Bid64, Complex};
    /// let zero = Complex::new(Bid64::ZERO, Bid64::ZERO);
    /// let one = Complex::new(Bid64::ONE, Bid64::ZERO);
    /// let mut output = [zero; 3];
    /// let mut scratch = [zero; 8];
    /// Complex::try_convolve_with_scratch(&[one, one], &[one, -one], &mut output, &mut scratch)?;
    /// assert_eq!(output, [one, zero, -one]);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Reject invalid lengths, nonfinite inputs and short scratch before
    /// any writes. A wrong output length gives [`ConversionError::Invalid`].
    /// Short scratch gives [`ConversionError::Range`]. An arithmetic
    /// error can change scratch. Output is unchanged on every error.
    pub fn try_convolve_with_scratch(
        a: &[Self],
        b: &[Self],
        output: &mut [Self],
        scratch: &mut [Self],
    ) -> Result<(), ConversionError> {
        let len = Self::linear_input(a, b, output.len())?;
        let work = scratch.get_mut(..len).ok_or(ConversionError::Range)?;
        Self::linear_product(a, b, output, work)
    }

    /// Compute [`Self::try_convolve_with_scratch`] with a workspace
    /// reserved internally.
    ///
    /// # Errors
    ///
    /// As for [`Self::try_convolve_with_scratch`]. A failed workspace
    /// reservation gives [`ConversionError::Range`] before any writes.
    #[cfg(feature = "alloc")]
    pub fn try_convolve(
        a: &[Self],
        b: &[Self],
        output: &mut [Self],
    ) -> Result<(), ConversionError> {
        use alloc::vec::Vec;

        let len = Self::linear_input(a, b, output.len())?;
        let mut work = Vec::new();
        work.try_reserve_exact(len)
            .map_err(|_| ConversionError::Range)?;
        work.resize(len, Self::new(T::ZERO, T::ZERO));
        Self::linear_product(a, b, output, &mut work)
    }

    /// Validate output and workspace sizes before padding either input.
    fn linear_layout(n: usize, m: usize) -> Result<(usize, usize), ConversionError> {
        if n == 0 || m == 0 {
            return Err(ConversionError::Invalid);
        }
        let out = n.checked_add(m - 1).ok_or(ConversionError::Range)?;
        let padded = out
            .checked_next_power_of_two()
            .ok_or(ConversionError::Range)?;
        let work = padded.checked_mul(2).ok_or(ConversionError::Range)?;
        core::alloc::Layout::array::<Self>(work).map_err(|_| ConversionError::Range)?;
        let _ = Self::index(padded)?;
        Ok((out, work))
    }

    /// Validate both finite input sequences and the full destination.
    fn linear_input(a: &[Self], b: &[Self], output: usize) -> Result<usize, ConversionError> {
        let (out, work) = Self::linear_layout(a.len(), b.len())?;
        if out != output {
            return Err(ConversionError::Invalid);
        }
        if !a.iter().chain(b).all(Self::finite_sample) {
            return Err(ConversionError::NonFinite);
        }
        Ok(work)
    }

    /// M ≥ n+m−1 places every contributing index sum below M.
    /// The cyclic convolution therefore has no wraparound contributions.
    fn linear_product(
        a: &[Self],
        b: &[Self],
        output: &mut [Self],
        work: &mut [Self],
    ) -> Result<(), ConversionError> {
        let (left, right) = work.split_at_mut(work.len() / 2);
        for (target, source) in [(&mut *left, a), (&mut *right, b)] {
            let (head, tail) = target.split_at_mut(source.len());
            head.copy_from_slice(source);
            tail.fill(Self::new(T::ZERO, T::ZERO));
        }
        Self::cyclic_product(left, right)?;
        output.copy_from_slice(left.get(..output.len()).ok_or(ConversionError::Range)?);
        Ok(())
    }

    /// Multiply two equal power-of-two sequences modulo z^M−1. Return
    /// the normalized result in the first buffer, overwriting both.
    fn cyclic_product(a: &mut [Self], b: &mut [Self]) -> Result<(), ConversionError> {
        Self::try_fft(a, FftDirection::Forward)?;
        Self::try_fft(b, FftDirection::Forward)?;
        for (x, y) in a.iter_mut().zip(b) {
            *x = Self::fft_product(*x, *y)?;
        }
        Self::try_fft(a, FftDirection::Inverse)
    }

    /// The caller supplied exactly two zero-filled buffers of length M.
    /// Writing c(k) for the chirp, the DFT kernel factors as
    /// c(j)c(k)conj(c(j−k)). Mirror the last factor for negative offsets.
    fn bluestein(
        samples: &mut [Self],
        direction: FftDirection,
        work: &mut [Self],
    ) -> Result<(), ConversionError> {
        let n = samples.len();
        let denominator = Self::index(n)?;
        let (a, b) = work.split_at_mut(work.len() / 2);
        let (head, tail) = b.split_at_mut(n);
        for (k, ((x, y), z)) in samples
            .iter()
            .zip(a.iter_mut())
            .zip(head.iter_mut())
            .enumerate()
        {
            let c = Self::chirp(k, n, denominator, direction)?;
            *y = Self::fft_product(*x, c)?;
            *z = c.conj();
        }
        for (to, from) in tail.iter_mut().rev().zip(head.iter().skip(1)) {
            *to = *from;
        }
        Self::cyclic_product(a, b)?;

        // The inverse above normalizes the convolution by M. Only the
        // inverse DFT of the original samples needs the further 1/N.
        let output = a.get_mut(..n).ok_or(ConversionError::Range)?;
        for (k, y) in output.iter_mut().enumerate() {
            *y = Self::fft_product(*y, Self::chirp(k, n, denominator, direction)?)?;
            if direction == FftDirection::Inverse {
                *y = Self::new(y.re.try_div(&denominator)?, y.im.try_div(&denominator)?);
                if !y.finite_sample() {
                    return Err(ConversionError::Range);
                }
            }
        }
        samples.copy_from_slice(output);
        Ok(())
    }
}

#[cfg(all(test, target_pointer_width = "64"))]
#[test]
fn phase_square_wider_than_usize() -> Result<(), ConversionError> {
    type C = Complex<crate::Bid128>;
    // (N-1)^2/N = N-2+1/N, so odd N flips both components.
    let n = (1usize << 40) + 1;
    let denominator = C::index(n)?;
    for direction in [FftDirection::Forward, FftDirection::Inverse] {
        assert_eq!(
            C::chirp(n - 1, n, denominator, direction)?,
            -C::chirp(1, n, denominator, direction)?
        );
    }
    Ok(())
}
