//! Sign, normalization, range and comparison to a direct Acb DFT.

use numkit::{
    Bid32, Bid64, Complex, ConversionError,
    FftDirection::{Forward, Inverse},
};

#[test]
fn phase_and_order() -> Result<(), ConversionError> {
    let z = Complex::new(Bid64::ZERO, Bid64::ZERO);
    let x = Complex::new(Bid64::ONE, Bid64::ZERO);
    let i = Complex::new(Bid64::ZERO, Bid64::ONE);
    let original = [z, x, z, z];
    let mut data = original;
    Complex::try_fft(&mut data, Forward)?;
    assert_eq!(data, [x, -i, -x, i]);
    Complex::try_fft(&mut data, Inverse)?;
    assert_eq!(data, original);
    let mut singleton = [i];
    Complex::try_fft(&mut singleton, Inverse)?;
    assert_eq!(singleton, [i]);
    Ok(())
}

#[test]
fn errors_before_permutation() {
    let x = Complex::new(Bid32::ONE, Bid32::ZERO);
    let y = Complex::new(Bid32::ZERO, Bid32::ONE);
    let mut data = [x, y, x];
    assert_eq!(
        Complex::try_fft(&mut data, Forward),
        Err(ConversionError::Invalid)
    );
    assert_eq!(data, [x, y, x]);
    assert_eq!(
        Complex::try_fft(&mut data[..0], Inverse),
        Err(ConversionError::Invalid)
    );
    let bad = Complex::new(Bid32::INFINITY, Bid32::ONE);
    let mut data = [x, y, bad, x];
    assert_eq!(
        Complex::try_fft(&mut data, Forward),
        Err(ConversionError::NonFinite)
    );
    assert_eq!(data, [x, y, bad, x]);
}

#[test]
fn inverse_range() -> Result<(), ConversionError> {
    let zero = Complex::new(Bid32::ZERO, Bid32::ZERO);
    let large = Complex::new(Bid32::MAX, -Bid32::MAX);
    let tiny = Complex::new(Bid32::MIN_POSITIVE_SUBNORMAL, Bid32::ZERO);
    for x in [large, tiny] {
        let mut data = [x, x];
        Complex::try_fft(&mut data, Inverse)?;
        assert_eq!(data, [x, zero]);
    }
    assert_eq!(
        Complex::try_fft(&mut [large, large], Forward),
        Err(ConversionError::Range)
    );
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn direct_dft_and_round_trip() -> Result<(), Box<dyn std::error::Error>> {
    use numkit::{Bid96, Bid128, Bid256, Decimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256};
    let reference = include_str!("fft.txt")
        .split_whitespace()
        .map(str::parse::<Decimal>)
        .collect::<Result<Vec<_>, _>>()?;
    assert_eq!(reference.len(), 32);
    macro_rules! check {
        ($($ty:ident),+) => {$({
            let input: [Complex<$ty>;16] = core::array::from_fn(|j| {
                let index = j as i64;
                Complex::new($ty::try_from(index * index % 11 - 5).unwrap(),
                             $ty::try_from(index * 3 % 7 - 3).unwrap())
            });
            let mut data = input;
            Complex::try_fft(&mut data, Forward)?;
            let tol = Decimal::new(1, $ty::DIGITS as i32 - 3);
            for (x,y) in data.iter().flat_map(|z|[z.re,z.im]).zip(&reference) {
                assert!((Decimal::from(x) - y).abs() < tol, "{} vs {y}",x);
            }
            Complex::try_fft(&mut data, Inverse)?;
            for (x,y) in data.iter().zip(&input) {
                assert!((Decimal::from(x.re) - Decimal::from(y.re)).abs() < tol);
                assert!((Decimal::from(x.im) - Decimal::from(y.im)).abs() < tol);
            }
        })+};
    }
    check!(
        Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
    );
    Ok(())
}
