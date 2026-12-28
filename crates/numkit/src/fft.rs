//! Discrete Fourier transforms on decimal complex samples.

#[cfg(feature = "alloc")]
use alloc::vec::Vec;

use crate::{Complex, ConversionError, DecimalInterchange, DecimalTrig, Fixed128, PairScalar};

mod axes;
mod bluestein;
mod real;

/// Sign and normalization of a discrete Fourier transform.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FftDirection {
    /// Negative sign in the exponential. The DC bin is the sum of inputs.
    Forward,
    /// Positive sign in the exponential, with a total normalization of 1/N.
    Inverse,
}

impl<T: DecimalInterchange + DecimalTrig + PairScalar> Complex<T> {
    /// Transform a nonempty power-of-two slice in place, in natural order.
    /// Uses O(N log N) scalar work and constant auxiliary storage. Each
    /// stage computes each distinct rotation once at the scalar precision.
    /// The inverse divides each butterfly by two. Rounding accumulates
    /// across stages and the inverse is approximate.
    ///
    /// ```
    /// use numkit::{Bid64, Complex, FftDirection};
    /// let one = Complex::new(Bid64::ONE, Bid64::ZERO);
    /// let zero = Complex::new(Bid64::ZERO, Bid64::ZERO);
    /// let mut samples = [one, zero, zero, zero];
    /// Complex::try_fft(&mut samples, FftDirection::Forward)?;
    /// assert_eq!(samples, [one; 4]);
    /// Complex::try_fft(&mut samples, FftDirection::Inverse)?;
    /// assert_eq!(samples, [one, zero, zero, zero]);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Before mutation rejects a length other than a positive power of two,
    /// a length not exactly representable by the scalar, and nonfinite data.
    /// An elementary operation error or nonfinite intermediate during the
    /// transform can leave a partially transformed slice.
    #[expect(
        clippy::indexing_slicing,
        reason = "each half of an exact block has half_len elements"
    )]
    pub fn try_fft(samples: &mut [Self], direction: FftDirection) -> Result<(), ConversionError> {
        let n = samples.len();
        if !n.is_power_of_two() {
            return Err(ConversionError::Invalid);
        }
        let _ = Self::index(n)?;
        if !samples.iter().all(Self::finite_sample) {
            return Err(ConversionError::NonFinite);
        }
        if n == 1 {
            return Ok(());
        }
        let half = T::try_from_exact(&Fixed128::<1>::from_raw(5))?;
        let bits = n.trailing_zeros();
        for i in 0..n {
            let j = i.reverse_bits() >> (usize::BITS - bits);
            if j > i {
                samples.swap(i, j);
            }
        }
        for stage in 1..=bits {
            let len = 1usize << stage;
            let half_len = len / 2;
            let denominator = Self::index(half_len)?;
            for k in 0..half_len {
                let w = Self::rotation(k, denominator, direction)?;
                for chunk in samples.chunks_exact_mut(len) {
                    let (lo, hi) = chunk.split_at_mut(half_len);
                    let a = lo[k];
                    let b = hi[k] * w;
                    if !b.finite_sample() {
                        return Err(ConversionError::Range);
                    }
                    let (sum, difference) = match direction {
                        FftDirection::Forward => (
                            Self::new(a.re.try_add(&b.re)?, a.im.try_add(&b.im)?),
                            Self::new(a.re.try_sub(&b.re)?, a.im.try_sub(&b.im)?),
                        ),
                        // Fuse both half-products. This also preserves a pair
                        // of identical least subnormals in the inverse sum.
                        FftDirection::Inverse => (
                            Self::new(
                                T::sum_products(&a.re, &half, &b.re, &half),
                                T::sum_products(&a.im, &half, &b.im, &half),
                            ),
                            Self::new(
                                T::difference_products(&a.re, &half, &b.re, &half),
                                T::difference_products(&a.im, &half, &b.im, &half),
                            ),
                        ),
                    };
                    if !sum.finite_sample() || !difference.finite_sample() {
                        return Err(ConversionError::Range);
                    }
                    lo[k] = sum;
                    hi[k] = difference;
                }
            }
        }
        Ok(())
    }

    /// Reserve the checked workspace before initializing any samples.
    #[cfg(feature = "alloc")]
    fn fft_buffer(len: usize) -> Result<Vec<Self>, ConversionError> {
        let mut work = Vec::new();
        work.try_reserve_exact(len)
            .map_err(|_| ConversionError::Range)?;
        work.resize(len, Self::new(T::ZERO, T::ZERO));
        Ok(work)
    }

    /// Power-of-two lengths have no trailing decimal zeros. If a length
    /// fits exactly then every smaller nonnegative index does as well.
    fn index(k: usize) -> Result<T, ConversionError> {
        T::try_from_exact(&Fixed128::<0>::from_raw(k as i128))
    }

    /// Check both components before entering a new transform stage.
    fn finite_sample(&self) -> bool {
        self.re.is_finite() && self.im.is_finite()
    }

    /// Use half-turn arguments instead of multiplying by a rounded pi.
    fn rotation(
        k: usize,
        denominator: T,
        direction: FftDirection,
    ) -> Result<Self, ConversionError> {
        if k == 0 {
            return Ok(Self::new(T::ONE, T::ZERO));
        }
        let x = Self::index(k)?.try_div(&denominator)?;
        let sine = x.try_sin_pi()?;
        let imaginary = match direction {
            FftDirection::Forward => -sine,
            FftDirection::Inverse => sine,
        };
        let w = Self::new(x.try_cos_pi()?, imaginary);
        if !w.finite_sample() {
            return Err(ConversionError::Range);
        }
        Ok(w)
    }
}

mod cosine_sine;
