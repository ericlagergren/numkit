//! Independent Fourier transforms with bounded, disjoint workspaces.

use core::fmt;

use numkit::{Complex, ConversionError, DecimalInterchange, DecimalTrig, FftDirection, PairScalar};

/// Batch FFT failures. The input is immutable and no partial output is returned.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FftError {
    /// The frame length is unsupported or the final frame is incomplete.
    Length {
        /// Total input sample count.
        samples: usize,
        /// Requested samples per transform.
        frame_len: usize,
        /// Scalar length error, or [`ConversionError::Invalid`] for a partial frame.
        source: ConversionError,
    },
    /// Caller-provided scratch does not fit one transform.
    Scratch {
        /// Required number of complex elements for one workspace.
        required: usize,
        /// Available number of complex elements.
        provided: usize,
    },
    /// Capacity overflow or failure to reserve the output or scratch.
    Storage,
    /// Failure of the first unsuccessful frame in input order.
    Frame {
        /// Zero-based frame index, independent of worker count.
        index: usize,
        /// Underlying transform error.
        source: ConversionError,
    },
}

impl fmt::Display for FftError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Length {
                samples,
                frame_len,
                source,
            } => {
                write!(
                    f,
                    "{source} for FFT length {frame_len} with {samples} samples"
                )
            }
            Self::Scratch { required, provided } => {
                write!(
                    f,
                    "FFT scratch needs {required} elements, received {provided}"
                )
            }
            Self::Storage => f.write_str("cannot reserve FFT batch storage"),
            Self::Frame { index, source } => write!(f, "{source} in FFT frame {index}"),
        }
    }
}

impl core::error::Error for FftError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Length { source, .. } | Self::Frame { source, .. } => Some(source),
            Self::Scratch { .. } | Self::Storage => None,
        }
    }
}

/// Transform contiguous, independent frames on the current Rayon pool.
///
/// Each frame uses [`Complex::try_fft_with_scratch`] in its original
/// operation order. Output frames and bins stay in input order. Inverse
/// normalization is by the frame length. The result is a new vector.
/// A valid frame length and no input produce an empty vector.
pub trait ParallelFft {
    /// Complex sample type.
    type Item;

    /// Allocate up to one [`Complex::fft_scratch_len`] workspace per
    /// worker, capped by the number of frames. Powers of two require none.
    ///
    /// # Errors
    ///
    /// Check the frame length, then exact divisibility, before reserving
    /// storage. After these checks, return the first failed frame in input
    /// order. See [`FftError`].
    fn par_fft(
        &self,
        frame_len: usize,
        direction: FftDirection,
    ) -> Result<Vec<Self::Item>, FftError>;

    /// Supply reusable scratch in complex elements. For lengths needing
    /// scratch, each complete workspace admits one concurrent transform,
    /// up to the current pool size or frame count. A single workspace
    /// processes all frames serially. Initial scratch contents are ignored.
    /// Any suffix after these workspaces remains untouched, including on
    /// transform failure. Power-of-two lengths ignore scratch entirely.
    ///
    /// # Errors
    ///
    /// As [`Self::par_fft`], with an additional [`FftError::Scratch`]
    /// check before reserving output. An empty input needs no scratch.
    /// On [`FftError::Frame`] the active scratch prefix can change,
    /// including work for frames after the failure.
    fn par_fft_with_scratch(
        &self,
        frame_len: usize,
        direction: FftDirection,
        scratch: &mut [Self::Item],
    ) -> Result<Vec<Self::Item>, FftError>;
}

impl<T> ParallelFft for [Complex<T>]
where
    T: DecimalInterchange + DecimalTrig + PairScalar + Send,
{
    type Item = Complex<T>;

    fn par_fft(
        &self,
        frame_len: usize,
        direction: FftDirection,
    ) -> Result<Vec<Self::Item>, FftError> {
        transform(self, frame_len, direction, None)
    }

    fn par_fft_with_scratch(
        &self,
        frame_len: usize,
        direction: FftDirection,
        scratch: &mut [Self::Item],
    ) -> Result<Vec<Self::Item>, FftError> {
        transform(self, frame_len, direction, Some(scratch))
    }
}

fn transform<T>(
    input: &[Complex<T>],
    frame_len: usize,
    direction: FftDirection,
    scratch: Option<&mut [Complex<T>]>,
) -> Result<Vec<Complex<T>>, FftError>
where
    T: DecimalInterchange + DecimalTrig + PairScalar + Send,
{
    let length = |source| FftError::Length {
        samples: input.len(),
        frame_len,
        source,
    };
    let required = Complex::<T>::fft_scratch_len(frame_len).map_err(length)?;
    if !input.len().is_multiple_of(frame_len) {
        return Err(length(ConversionError::Invalid));
    }
    let frames = input.len() / frame_len;
    if frames == 0 {
        return Ok(Vec::new());
    }
    let mut lanes = frames;
    if let Some(buffer) = scratch.as_ref()
        && let Some(capacity) = buffer.len().checked_div(required)
    {
        if capacity == 0 {
            return Err(FftError::Scratch {
                required,
                provided: buffer.len(),
            });
        }
        lanes = lanes.min(capacity);
    }
    if lanes > 1 {
        lanes = lanes.min(rayon::current_num_threads());
    }
    let live = lanes.checked_mul(required).ok_or(FftError::Storage)?;
    let mut owned = Vec::new();
    let work = match scratch {
        Some(buffer) => &mut buffer[..live],
        None => {
            owned
                .try_reserve_exact(live)
                .map_err(|_| FftError::Storage)?;
            owned.resize(live, Complex::new(T::ZERO, T::ZERO));
            owned.as_mut_slice()
        }
    };
    let mut output = Vec::new();
    output
        .try_reserve_exact(input.len())
        .map_err(|_| FftError::Storage)?;
    output.extend_from_slice(input);
    execute(&mut output, work, frame_len, direction, 0, lanes)?;
    Ok(output)
}

// Each leaf owns a nonempty group of whole frames and exactly one
// reusable workspace (possibly empty). Dividing the scratch slice by
// lanes also works for radix two, where both child slices are empty.
fn execute<T>(
    output: &mut [Complex<T>],
    work: &mut [Complex<T>],
    frame_len: usize,
    direction: FftDirection,
    first: usize,
    lanes: usize,
) -> Result<(), FftError>
where
    T: DecimalInterchange + DecimalTrig + PairScalar + Send,
{
    if lanes == 1 {
        for (i, frame) in output.chunks_exact_mut(frame_len).enumerate() {
            Complex::try_fft_with_scratch(frame, direction, work).map_err(|source| {
                FftError::Frame {
                    index: first + i,
                    source,
                }
            })?;
        }
        return Ok(());
    }
    // The first frames % lanes leaves each take one extra frame.
    // Both products below fit their original slice lengths.
    let frames = output.len() / frame_len;
    let left = lanes / 2;
    let count = (frames / lanes) * left + (frames % lanes).min(left);
    let (a, b) = output.split_at_mut(count * frame_len);
    let (x, y) = work.split_at_mut((work.len() / lanes) * left);
    let (earlier, later) = rayon::join(
        || execute(a, x, frame_len, direction, first, left),
        || execute(b, y, frame_len, direction, first + count, lanes - left),
    );
    earlier.and(later)
}
