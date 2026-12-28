//! Independent frames, serial bit parity and deterministic first failures.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Complex, ConversionError, DecimalInterchange, DecimalTrig,
    Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
    FftDirection::{Forward, Inverse},
    PairScalar,
};
use numkit_rayon::{FftError, ParallelFft};
use rayon::ThreadPoolBuilder;

type Test = Result<(), Box<dyn std::error::Error>>;
type C = Complex<Bid32>;
const ZERO: C = C::new(Bid32::ZERO, Bid32::ZERO);
const ONE: C = C::new(Bid32::ONE, Bid32::ZERO);
const BAD: C = C::new(Bid32::ZERO, Bid32::INFINITY);

fn parity<T>()
where
    T: DecimalInterchange + DecimalTrig + PairScalar + Send,
{
    // Include cohorts with negative zero and subnormal components.
    let pattern = [
        Complex::new(-T::ZERO, T::ONE),
        Complex::new(T::ONE, -T::ONE),
        Complex::new(T::ZERO, T::MIN_POSITIVE_SUBNORMAL),
        Complex::new(-T::ONE, T::ZERO),
        Complex::new(T::MIN_POSITIVE_SUBNORMAL, -T::ZERO),
    ];
    let equal = |a: &[Complex<T>], b: &[Complex<T>]| {
        assert_eq!(a.len(), b.len());
        assert!(a.iter().zip(b).all(|(x, y)| {
            x.re.to_bits() == y.re.to_bits() && x.im.to_bits() == y.im.to_bits()
        }));
    };
    for n in [1, 3, 4] {
        let input: Vec<_> = pattern.iter().copied().cycle().take(n * 5).collect();
        let original = input.clone();
        for direction in [Forward, Inverse] {
            let mut expected = original.clone();
            for frame in expected.chunks_exact_mut(n) {
                Complex::try_fft_any(frame, direction).unwrap();
            }
            equal(&input.par_fft(n, direction).unwrap(), &expected);
            let len = Complex::<T>::fft_scratch_len(n).unwrap();
            let mut work = vec![Complex::new(T::INFINITY, T::ZERO); 2 * len + 1];
            let result = input.par_fft_with_scratch(n, direction, &mut work).unwrap();
            equal(&result, &expected);
            equal(&input, &original);
            assert!(work[2 * len].re == T::INFINITY);
        }
    }
}

#[test]
fn all_interchange_formats_match_serial_bits() -> Test {
    ThreadPoolBuilder::new()
        .num_threads(3)
        .build()?
        .install(|| {
            parity::<Bid32>();
            parity::<Bid64>();
            parity::<Bid96>();
            parity::<Bid128>();
            parity::<Bid256>();
            parity::<Dpd32>();
            parity::<Dpd64>();
            parity::<Dpd96>();
            parity::<Dpd128>();
            parity::<Dpd256>();
        });
    Ok(())
}

#[test]
fn independent_phase_and_local_normalization() -> Test {
    let i = C::new(Bid32::ZERO, Bid32::ONE);
    // Three independent four-point DFTs in a twelve-sample buffer.
    let frames = [
        ONE, ZERO, ZERO, ZERO, ZERO, ONE, ZERO, ZERO, ZERO, ZERO, ONE, ZERO,
    ];
    let transformed = frames.par_fft(4, Forward)?;
    assert_eq!(
        transformed,
        [ONE, ONE, ONE, ONE, ONE, -i, -ONE, i, ONE, -ONE, ONE, -ONE]
    );
    assert_eq!(transformed.par_fft(4, Inverse)?, frames);
    let tiny = C::new(
        Bid32::MIN_POSITIVE_SUBNORMAL,
        -Bid32::MIN_POSITIVE_SUBNORMAL,
    );
    let large = C::new(Bid32::MAX, -Bid32::MAX);
    assert_eq!(
        [tiny, tiny, large, large].par_fft(2, Inverse)?,
        [tiny, ZERO, large, ZERO]
    );
    Ok(())
}

#[test]
fn uneven_batches_use_only_complete_workspaces_per_active_lane() -> Test {
    let n = 5;
    let required = C::fft_scratch_len(n)?;
    for threads in [1, 2, 4] {
        let pool = ThreadPoolBuilder::new().num_threads(threads).build()?;
        for count in [1, 3, 7, 11] {
            let data: Vec<_> = (0..count * n)
                .map(|j| if j % 3 == 0 { ONE } else { -ONE })
                .collect();
            let mut expected = data.clone();
            for row in expected.chunks_exact_mut(n) {
                C::try_fft_any(row, Forward)?;
            }
            for capacity in [1, 2, 3, 5] {
                let mut work = vec![BAD; capacity * required + required - 1];
                let active = required * threads.min(count).min(capacity);
                let got = pool.install(|| data.par_fft_with_scratch(n, Forward, &mut work))?;
                assert_eq!(got, expected);
                assert!(work[..active].iter().all(|x| x != &BAD));
                assert!(work[active..].iter().all(|x| x == &BAD));
                // Scratch contains previous transform data on the second pass.
                let again = pool.install(|| data.par_fft_with_scratch(n, Forward, &mut work))?;
                assert_eq!(again, expected);
            }
        }
    }
    Ok(())
}

#[test]
fn invalid_lengths_and_capacity_precede_work() -> Test {
    let mut work = [BAD; 15];
    for (n, source) in [
        (0, ConversionError::Invalid),
        (usize::MAX, ConversionError::Range),
        (1 << 24, ConversionError::Inexact),
    ] {
        assert_eq!(
            [ZERO; 0].par_fft(n, Forward),
            Err(FftError::Length {
                samples: 0,
                frame_len: n,
                source,
            })
        );
    }
    assert!(
        [ZERO; 0]
            .par_fft_with_scratch(3, Forward, &mut [])?
            .is_empty()
    );
    assert_eq!(
        [BAD; 4].par_fft_with_scratch(3, Forward, &mut work),
        Err(FftError::Length {
            samples: 4,
            frame_len: 3,
            source: ConversionError::Invalid
        })
    );
    assert_eq!(
        [BAD; 3].par_fft_with_scratch(3, Forward, &mut work),
        Err(FftError::Scratch {
            required: 16,
            provided: 15
        })
    );
    assert_eq!(
        [ONE, ZERO].par_fft_with_scratch(2, Forward, &mut work)?,
        [ONE, ONE]
    );
    assert_eq!(work, [BAD; 15]);
    Ok(())
}

#[test]
fn first_frame_failure_is_independent_of_scheduling() -> Test {
    for threads in [1, 2, 4] {
        let pool = ThreadPoolBuilder::new().num_threads(threads).build()?;
        for n in [2, 3] {
            let required = C::fft_scratch_len(n)?;
            for first in [0, 1, 3, 5] {
                let mut data = vec![ZERO; 7 * n];
                // For n=3 the convolution itself exceeds range.
                let large = C::new(Bid32::MAX, Bid32::ZERO);
                data[first * n] = large;
                if n == 2 {
                    data[first * n + 1] = large;
                }
                data[6 * n] = BAD;
                for source in [ConversionError::Range, ConversionError::NonFinite] {
                    if source == ConversionError::NonFinite {
                        data[first * n] = BAD;
                    }
                    let expected = FftError::Frame {
                        index: first,
                        source,
                    };
                    let copy = data.clone();
                    let error = pool.install(|| data.par_fft(n, Forward)).unwrap_err();
                    assert_eq!(error, expected);
                    assert!(std::error::Error::source(&error).is_some());
                    for lanes in [1, 2, threads] {
                        let mut work = vec![BAD; lanes * required + 1];
                        let result =
                            pool.install(|| data.par_fft_with_scratch(n, Forward, &mut work));
                        assert_eq!(result, Err(expected.clone()));
                        assert_eq!(work[lanes * required], BAD);
                        assert_eq!(data, copy);
                    }
                }
            }
        }
    }
    Ok(())
}
