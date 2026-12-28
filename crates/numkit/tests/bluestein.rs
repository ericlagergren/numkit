//! Arbitrary-length transforms, scratch requirements and direct Acb checks.

use numkit::{
    Bid32, Bid64, Bid128, Complex, ConversionError,
    FftDirection::{Forward, Inverse},
};

#[test]
fn length_and_index_limits() {
    type C = Complex<Bid32>;
    assert_eq!(C::fft_scratch_len(0), Err(ConversionError::Invalid));
    for (n, len) in [(1, 0), (3, 16), (4, 0), (5, 32), (7, 32), (9, 64)] {
        assert_eq!(C::fft_scratch_len(n), Ok(len));
    }
    // 2^23 fits seven digits but 2^24 does not.
    assert_eq!(C::fft_scratch_len((1 << 22) - 1), Ok(1 << 24));
    for n in [(1 << 22) + 1, 1 << 24] {
        assert_eq!(C::fft_scratch_len(n), Err(ConversionError::Inexact));
    }
    // Overflow in doubling, rounding up, combining buffers or byte size.
    for n in [
        usize::MAX,
        usize::MAX / 3,
        usize::MAX / 5,
        (1 << (usize::BITS - 6)) + 1,
    ] {
        assert_eq!(
            Complex::<Bid128>::fft_scratch_len(n),
            Err(ConversionError::Range)
        );
    }
}

#[test]
fn reject_before_mutation() {
    let x = Complex::new(Bid32::ONE, Bid32::ZERO);
    let y = Complex::new(Bid32::ZERO, Bid32::ONE);
    let bad = Complex::new(Bid32::ONE, Bid32::INFINITY);
    let mut work = [y; 16];
    let mut data = [x, y, x];
    assert_eq!(
        Complex::try_fft_with_scratch(&mut data[..0], Forward, &mut work),
        Err(ConversionError::Invalid)
    );
    assert_eq!(
        Complex::try_fft_with_scratch(&mut data, Forward, &mut work[..15]),
        Err(ConversionError::Range)
    );
    assert_eq!(data, [x, y, x]);
    data[2] = bad;
    assert_eq!(
        Complex::try_fft_with_scratch(&mut data, Inverse, &mut work),
        Err(ConversionError::NonFinite)
    );
    assert_eq!(data, [x, y, bad]);
    assert_eq!(work, [y; 16]);
}

#[test]
fn workspace_and_radix_two_delegation() -> Result<(), ConversionError> {
    let x = Complex::new(Bid64::ONE, Bid64::ZERO);
    let z = Complex::new(Bid64::ZERO, Bid64::ZERO);
    let bad = Complex::new(Bid64::INFINITY, Bid64::ZERO);
    let mut work = [bad; 18];
    let mut power = [x, z, z, z];
    Complex::try_fft_with_scratch(&mut power, Forward, &mut work)?;
    assert_eq!(power, [x; 4]);
    assert_eq!(work, [bad; 18]);
    Complex::try_fft_with_scratch(&mut power, Inverse, &mut [])?;
    assert_eq!(power, [x, z, z, z]);
    let mut data = [z; 3];
    Complex::try_fft_with_scratch(&mut data, Forward, &mut work)?;
    assert_eq!(data, [z; 3]);
    assert_eq!(work[16..], [bad; 2]);
    #[cfg(feature = "alloc")]
    {
        Complex::try_fft_any(&mut power, Forward)?;
        assert_eq!(power, [x; 4]);
    }
    Ok(())
}

#[test]
fn overflow_keeps_non_power_inputs() {
    let large = Complex::new(Bid32::MAX, Bid32::ZERO);
    let zero = Complex::new(Bid32::ZERO, Bid32::ZERO);
    // Both exact outputs are finite, but the convolution needs more range.
    for (input, direction) in [([large, zero, zero], Forward), ([large; 3], Inverse)] {
        let mut data = input;
        assert_eq!(
            Complex::try_fft_with_scratch(&mut data, direction, &mut [zero; 16]),
            Err(ConversionError::Range)
        );
        assert_eq!(data, input);
        #[cfg(feature = "alloc")]
        {
            assert_eq!(
                Complex::try_fft_any(&mut data, direction),
                Err(ConversionError::Range)
            );
            assert_eq!(data, input);
        }
    }
}

#[test]
fn quarter_turn_impulse() -> Result<(), Box<dyn std::error::Error>> {
    let zero = Complex::new(Bid64::ZERO, Bid64::ZERO);
    let one = Complex::new(Bid64::ONE, Bid64::ZERO);
    let i = Complex::new(Bid64::ZERO, Bid64::ONE);
    let tol: Bid64 = "1e-13".parse()?;
    let mut data = [zero; 12];
    data[3] = one;
    Complex::try_fft_with_scratch(&mut data, Forward, &mut [zero; 64])?;
    for (z, target) in data.iter().zip([one, -i, -one, i].into_iter().cycle()) {
        assert!((z.re - target.re).abs() < tol && (z.im - target.im).abs() < tol);
    }
    Ok(())
}

#[test]
fn near_cancellation() -> Result<(), Box<dyn std::error::Error>> {
    // Away from DC, the seven roots of unity sum to zero. The perturbation
    // at index zero contributes exactly epsilon to every bin.
    let eps: Bid128 = "1e-20".parse()?;
    let tol: Bid128 = "1e-30".parse()?;
    let unit = Complex::new(Bid128::ONE, Bid128::ZERO);
    let mut samples = [unit; 7];
    samples[0].re = Bid128::ONE + eps;
    let original = samples;
    let mut work = [unit; 32];
    Complex::try_fft_with_scratch(&mut samples, Forward, &mut work)?;
    for (j, x) in samples.iter().enumerate() {
        let expected = if j == 0 {
            Bid128::try_from(7i64)? + eps
        } else {
            eps
        };
        assert!((x.re - expected).abs() < tol && x.im.abs() < tol);
    }
    Complex::try_fft_with_scratch(&mut samples, Inverse, &mut work)?;
    for (x, y) in samples.iter().zip(&original) {
        assert!((x.re - y.re).abs() < tol && x.im.abs() < tol);
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn direct_dft_both_directions() -> Result<(), Box<dyn std::error::Error>> {
    use numkit::{Bid96, Bid256, Decimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256};
    let mut rows = include_str!("bluestein.txt").lines();
    for n in [3, 5, 6, 9, 10, 11, 15, 17] {
        for (direction, label) in [(Forward, "forward"), (Inverse, "inverse")] {
            assert_eq!(rows.next().unwrap(), format!("{n} {label}"));
            let reference = rows
                .by_ref()
                .take(n)
                .flat_map(str::split_whitespace)
                .map(str::parse::<Decimal>)
                .collect::<Result<Vec<_>, _>>()?;
            assert_eq!(reference.len(), 2 * n);
            macro_rules! check {
                ($($ty:ident),+) => {$({
                    let mut data: Vec<_> = (0..n as i64).map(|j| Complex::new(
                        $ty::try_from(j * j % 11 - 5).unwrap(),
                        $ty::try_from(j * 3 % 7 - 3).unwrap(),
                    )).collect();
                    let mut other = data.clone();
                    Complex::try_fft_any(&mut data, direction)?;
                    let len = Complex::<$ty>::fft_scratch_len(n)?;
                    let mut work = vec![other[0]; len];
                    Complex::try_fft_with_scratch(&mut other, direction, &mut work)?;
                    let tol = Decimal::new(1, $ty::DIGITS as i32 - 3);
                    let actual = data.iter().flat_map(|z| [z.re, z.im]);
                    let manual = other.iter().flat_map(|z| [z.re, z.im]);
                    for ((x, y), expected) in actual.zip(manual).zip(&reference) {
                        assert_eq!(x.to_bits(), y.to_bits());
                        assert!((Decimal::from(x) - expected).abs() < tol,
                            "{} {n} {label}: {x} vs {expected}", stringify!($ty));
                    }
                })+};
            }
            check!(
                Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
            );
        }
    }
    assert_eq!(rows.next(), None);
    Ok(())
}
