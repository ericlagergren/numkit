//! Real FFT packing, Hermitian reconstruction and independent reference sums.

use numkit::{Bid32, Bid64, Bid128, Complex, ConversionError};

type C = Complex<Bid64>;

#[test]
fn combined_workspace() {
    for (n, len) in [(1, 1), (2, 2), (3, 19), (8, 8), (9, 73)] {
        assert_eq!(C::real_fft_scratch_len(n), Ok(len));
    }
    assert_eq!(C::real_fft_scratch_len(0), Err(ConversionError::Invalid));
    assert_eq!(
        C::real_fft_scratch_len(usize::MAX),
        Err(ConversionError::Range)
    );
    // A power of two needs no complex FFT scratch, but even the N-element
    // real adapter buffer by itself would be too large in bytes.
    let huge = 1usize << (usize::BITS - 5);
    assert_eq!(Complex::<Bid128>::fft_scratch_len(huge), Ok(0));
    assert_eq!(
        Complex::<Bid128>::real_fft_scratch_len(huge),
        Err(ConversionError::Range)
    );
}

#[test]
fn one_and_two_samples() -> Result<(), ConversionError> {
    let unit = C::new(Bid64::ONE, Bid64::ZERO);
    let zero = C::new(Bid64::ZERO, Bid64::ZERO);
    let mut work = [unit; 2];
    let mut bins = [unit; 2];
    let mut result = [Bid64::ZERO; 2];
    C::try_rfft_with_scratch(&[-Bid64::ONE], &mut bins[..1], &mut work)?;
    assert_eq!(bins[0], -unit);
    assert_eq!(bins[0].im.to_bits(), Bid64::ZERO.to_bits());
    bins[0].im = -Bid64::ZERO;
    C::try_irfft_with_scratch(&bins[..1], &mut result[..1], &mut work)?;
    assert_eq!(result[0], -Bid64::ONE);

    let samples = [Bid64::ONE, -Bid64::ONE];
    C::try_rfft_with_scratch(&samples, &mut bins, &mut work)?;
    assert_eq!(bins, [zero, unit + unit]);
    bins[1].im = -Bid64::ZERO;
    C::try_irfft_with_scratch(&bins, &mut result, &mut work)?;
    assert_eq!(result, samples);
    Ok(())
}

#[test]
fn same_bin_count_different_lengths() -> Result<(), Box<dyn std::error::Error>> {
    let zero = C::new(Bid64::ZERO, Bid64::ZERO);
    let i = C::new(Bid64::ZERO, Bid64::ONE);
    let bins = [zero, i];
    let mut work = [i; 20];
    let mut out = [Bid64::ONE; 3];
    // For N=2 the last bin is Nyquist and cannot be imaginary.
    assert_eq!(
        C::try_irfft_with_scratch(&bins, &mut out[..2], &mut work),
        Err(ConversionError::Invalid)
    );
    assert_eq!(out, [Bid64::ONE; 3]);
    assert_eq!(work, [i; 20]);
    // For N=3 the omitted partner is -i. The normalized result is
    // [0, -sqrt(3)/3, sqrt(3)/3].
    C::try_irfft_with_scratch(&bins, &mut out, &mut work)?;
    let v: Bid64 = "0.5773502691896258".parse()?;
    let tol: Bid64 = "1e-14".parse()?;
    for (x, y) in out.iter().zip([Bid64::ZERO, -v, v]) {
        assert!((*x - y).abs() < tol);
    }
    let mut restored = [i; 2];
    C::try_rfft_with_scratch(&out, &mut restored, &mut work)?;
    assert_eq!(restored[0].im.to_bits(), Bid64::ZERO.to_bits());
    for (z, target) in restored.iter().zip(bins) {
        assert!((z.re - target.re).abs() < tol && (z.im - target.im).abs() < tol);
    }
    assert_eq!(work[19], i);
    Ok(())
}

#[test]
fn invalid_inputs_preserve_buffers() {
    use ConversionError::{Invalid, NonFinite, Range};
    let u = C::new(Bid64::ONE, Bid64::ZERO);
    let i = C::new(Bid64::ZERO, Bid64::ONE);
    let bad = C::new(Bid64::ZERO, Bid64::NAN);
    let mut bins = [u; 3];
    let mut work = [i; 19];
    let mut out = [Bid64::ONE; 3];
    assert_eq!(
        C::try_rfft_with_scratch(&[], &mut bins[..1], &mut work),
        Err(Invalid)
    );
    assert_eq!(
        C::try_irfft_with_scratch(&[u], &mut [], &mut work),
        Err(Invalid)
    );
    for count in [0, 1, 3] {
        assert_eq!(
            C::try_rfft_with_scratch(&out, &mut bins[..count], &mut work),
            Err(Invalid)
        );
        assert_eq!(
            C::try_irfft_with_scratch(&bins[..count], &mut out, &mut work),
            Err(Invalid)
        );
    }
    assert_eq!(
        C::try_rfft_with_scratch(&[Bid64::INFINITY], &mut bins[..1], &mut work),
        Err(NonFinite)
    );
    assert_eq!(
        C::try_irfft_with_scratch(&[u, bad], &mut out, &mut work),
        Err(NonFinite)
    );
    assert_eq!(
        C::try_irfft_with_scratch(&[i, u], &mut out, &mut work),
        Err(Invalid)
    );
    assert_eq!(
        C::try_irfft_with_scratch(&[i], &mut out[..1], &mut work),
        Err(Invalid)
    );
    assert_eq!(
        C::try_rfft_with_scratch(&out, &mut bins[..2], &mut work[..18]),
        Err(Range)
    );
    assert_eq!(
        C::try_irfft_with_scratch(&[u, u], &mut out, &mut work[..18]),
        Err(Range)
    );
    #[cfg(feature = "alloc")]
    {
        assert_eq!(C::try_rfft(&[Bid64::NAN], &mut bins[..1]), Err(NonFinite));
        assert_eq!(C::try_irfft(&[u, i], &mut out[..2]), Err(Invalid));
    }
    assert_eq!(work, [i; 19]);
    assert_eq!(bins, [u; 3]);
    assert_eq!(out, [Bid64::ONE; 3]);
}

#[test]
fn arithmetic_error_preserves_output() {
    let large = Complex::new(Bid32::MAX, Bid32::ZERO);
    let z = Complex::new(Bid32::ZERO, Bid32::ZERO);
    let mut work = [z; 19];
    let mut bins = [z; 2];
    let mut out = [Bid32::ONE; 3];
    assert_eq!(
        Complex::try_rfft_with_scratch(&[Bid32::MAX; 2], &mut bins, &mut work),
        Err(ConversionError::Range)
    );
    assert_eq!(bins, [z; 2]);
    assert_eq!(
        Complex::try_irfft_with_scratch(&[large; 2], &mut out, &mut work),
        Err(ConversionError::Range)
    );
    assert_eq!(out, [Bid32::ONE; 3]);
}

#[cfg(feature = "alloc")]
#[test]
fn direct_acb_and_arb_sums() -> Result<(), Box<dyn std::error::Error>> {
    use numkit::{Bid96, Bid256, Decimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256};
    let mut rows = include_str!("real_fft.txt").lines();
    for n in [1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 16, 17] {
        assert_eq!(rows.next().unwrap(), n.to_string());
        let count = n / 2 + 1;
        let expected = rows
            .by_ref()
            .take(count + n)
            .flat_map(str::split_whitespace)
            .map(str::parse::<Decimal>)
            .collect::<Result<Vec<_>, _>>()?;
        assert_eq!(expected.len(), 2 * count + n);
        macro_rules! check {
            ($($ty:ident),+) => {$({
                type Z = Complex<$ty>;
                let zero = Z::new($ty::ZERO, $ty::ZERO);
                let samples: Vec<_> = (0..n as i64).map(|j| $ty::try_from(j*j % 11 - 5).unwrap()).collect();
                let mut bins = vec![zero; count];
                let mut manual = vec![zero; count];
                let mut work = vec![zero; Z::real_fft_scratch_len(n)?];
                Z::try_rfft(&samples, &mut bins)?;
                Z::try_rfft_with_scratch(&samples, &mut manual, &mut work)?;
                for (k, (a, b)) in bins.iter().zip(&manual).enumerate() {
                    assert_eq!(a.re.to_bits(), b.re.to_bits());
                    assert_eq!(a.im.to_bits(), b.im.to_bits());
                    if k == 0 || 2 * k == n {
                        assert_eq!(a.im.to_bits(), $ty::ZERO.to_bits());
                    }
                }
                // Use an independent Hermitian input with nonzero imaginary
                // parts at every interior bin, including the final odd bin.
                for (k, z) in manual.iter_mut().enumerate() {
                    z.re = $ty::try_from((2 * k as i64 + 1) % 9 - 4)?;
                    z.im = if k == 0 || 2 * k == n { $ty::ZERO }
                        else { $ty::try_from(k as i64 % 3 + 1)? };
                }
                let mut out = vec![$ty::ZERO; n];
                let mut other = vec![$ty::ZERO; n];
                Z::try_irfft(&manual, &mut out)?;
                Z::try_irfft_with_scratch(&manual, &mut other, &mut work)?;
                for (a, b) in out.iter().zip(&other) {
                    assert_eq!(a.to_bits(), b.to_bits());
                }
                let actual = bins.iter().flat_map(|z| [z.re, z.im]).chain(out);
                let tol = Decimal::new(1, $ty::DIGITS as i32 - 3);
                for (v, want) in actual.zip(&expected) {
                    assert!((Decimal::from(v) - want).abs() < tol,
                        "{} length {n}: {v} vs {want}", stringify!($ty));
                }
            })+};
        }
        check!(
            Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
        );
    }
    assert_eq!(rows.next(), None);
    Ok(())
}
