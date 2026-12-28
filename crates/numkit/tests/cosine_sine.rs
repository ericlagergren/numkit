//! Real type-II transforms and normalized type-III inverses.

use numkit::{
    Bid32, Bid64, Bid128, Complex,
    ConversionError::{Inexact, Invalid, NonFinite, Range},
    FftDirection::{Forward, Inverse},
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn checked_lengths() {
    type C = Complex<Bid32>;
    for (n, len) in [
        (1, 1),
        (2, 2),
        (3, 19),
        (4, 4),
        (5, 37),
        (8, 8),
        (9, 73),
        (1 << 22, 1 << 22),
    ] {
        assert_eq!(C::dct_scratch_len(n), Ok(len));
        assert_eq!(C::dst_scratch_len(n), Ok(len));
    }
    assert_eq!(C::fft_scratch_len(1 << 23), Ok(0));
    // The FFT length fits, its doubled phase denominator does not.
    for (n, err) in [(0, Invalid), (1 << 23, Inexact), (usize::MAX, Range)] {
        assert_eq!(C::dct_scratch_len(n), Err(err));
        assert_eq!(C::dst_scratch_len(n), Err(err));
    }
    // Byte size exceeds isize::MAX even though the length fits.
    let n = 1usize << (usize::BITS - 6);
    assert_eq!(Complex::<Bid128>::dct_scratch_len(n), Err(Range));
}

#[test]
fn preflight_and_overflow_leave_samples_intact() {
    type C = Complex<Bid32>;
    for transform in [C::try_dct_with_scratch, C::try_dst_with_scratch] {
        let sentinel = Complex::new(Bid32::INFINITY, Bid32::ONE);
        let mut work = [sentinel; 20];
        let mut signal = [Bid32::ONE; 3];
        assert_eq!(transform(&mut [], Forward, &mut work), Err(Invalid));
        assert_eq!(transform(&mut signal, Forward, &mut work[..18]), Err(Range));
        assert_eq!(signal, [Bid32::ONE; 3]);
        signal[2] = Bid32::INFINITY;
        let original = signal;
        assert_eq!(transform(&mut signal, Inverse, &mut work), Err(NonFinite));
        assert_eq!(signal, original);
        assert_eq!(work, [sentinel; 20]);
        // The FFT itself fits. Scaling its real coefficient by two overflows.
        let mut single = [Bid32::MAX];
        assert_eq!(transform(&mut single, Forward, &mut work), Err(Range));
        assert_eq!(single, [Bid32::MAX]);
        // Exercise failure inside the convolution.
        let mut large = [Bid32::MAX, Bid32::ZERO, Bid32::ZERO];
        let original = large;
        assert_eq!(transform(&mut large, Forward, &mut work), Err(Range));
        assert_eq!(large, original);
        assert_eq!(work[19], sentinel);
    }
}

#[test]
fn singleton_and_subnormal_scaling() -> Test {
    type C = Complex<Bid32>;
    let tiny = Bid32::MIN_POSITIVE_SUBNORMAL;
    for transform in [C::try_dct_with_scratch, C::try_dst_with_scratch] {
        let mut work = [Complex::new(Bid32::INFINITY, Bid32::ZERO)];
        for value in [tiny, -tiny, Bid32::ONE, -Bid32::ONE] {
            let mut x = [value];
            transform(&mut x, Forward, &mut work)?;
            assert_eq!(x, [value + value]);
            transform(&mut x, Inverse, &mut work)?;
            assert_eq!(x, [value]);
        }
        let mut half = [tiny];
        transform(&mut half, Inverse, &mut work)?;
        assert_eq!(half, [Bid32::ZERO]);
    }
    // Rotating the alternating contribution at k=N/2 and doubling
    // gives sqrt(2) least subnormals, rounding to one.
    let mut x = [tiny, Bid32::ZERO];
    let mut work = [C::new(Bid32::ZERO, Bid32::ZERO); 2];
    C::try_dct_with_scratch(&mut x, Forward, &mut work)?;
    assert_eq!(x, [tiny + tiny, tiny]);
    Ok(())
}

#[test]
fn endpoint_weights_and_central_phase() -> Test {
    type C = Complex<Bid64>;
    type Transform =
        fn(&mut [Bid64], numkit::FftDirection, &mut [C]) -> Result<(), numkit::ConversionError>;
    let one = Bid64::ONE;
    let zero = Bid64::ZERO;
    let eight = Bid64::try_from(8i64)?;
    let sentinel = C::new(Bid64::INFINITY, Bid64::INFINITY);
    let mut work = [sentinel; 5];
    for (transform, source, spectrum) in [
        (
            C::try_dct_with_scratch as Transform,
            [one; 4],
            [eight, zero, zero, zero],
        ),
        (
            C::try_dst_with_scratch,
            [one, -one, one, -one],
            [zero, zero, zero, eight],
        ),
    ] {
        let mut data = source;
        transform(&mut data, Forward, &mut work)?;
        assert_eq!(data, spectrum);
        transform(&mut data, Inverse, &mut work)?;
        assert_eq!(data, source);
        assert_eq!(work[4], sentinel);
    }
    let target: Bid64 = "2.828427124746190".parse()?;
    let tol: Bid64 = "2e-14".parse()?;
    let mut x = [one, -one];
    C::try_dct_with_scratch(&mut x, Forward, &mut work)?;
    assert_eq!(x[0], zero);
    assert!((x[1] - target).abs() < tol);
    let mut x = [one, one];
    C::try_dst_with_scratch(&mut x, Forward, &mut work)?;
    assert_eq!(x[1], zero);
    assert!((x[0] - target).abs() < tol);
    C::try_dst_with_scratch(&mut x, Inverse, &mut work)?;
    assert!(x.iter().all(|v| (*v - one).abs() < tol));
    Ok(())
}

#[test]
fn sign_reversal_and_round_trip() -> Test {
    let src = [1i64, -4, 3, -2, 7, -9, 11].map(Bid128::try_from);
    let original: Vec<_> = src.into_iter().collect::<Result<_, _>>()?;
    let mut sine = original.clone();
    let mut cosine = original.clone();
    for x in cosine.iter_mut().skip(1).step_by(2) {
        *x = -*x;
    }
    let bad = Complex::new(Bid128::INFINITY, Bid128::ZERO);
    let mut work = [bad; 41];
    Complex::try_dst_with_scratch(&mut sine, Forward, &mut work)?;
    Complex::try_dct_with_scratch(&mut cosine, Forward, &mut work)?;
    assert!(sine.iter().eq(cosine.iter().rev()));
    Complex::try_dst_with_scratch(&mut sine, Inverse, &mut work)?;
    let tol: Bid128 = "1e-30".parse()?;
    assert!(sine.iter().zip(original).all(|(x, y)| (*x - y).abs() < tol));
    assert_eq!(work[39..], [bad; 2]);
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn direct_type_ii_and_type_iii_arb_sums() -> Test {
    use numkit::{Bid96, Bid256, Decimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256};
    let mut rows = include_str!("cosine_sine.txt").lines();
    for n in [1, 2, 3, 4, 5, 8, 9, 10, 17] {
        for basis in ["dct", "dst"] {
            for (direction, label) in [(Forward, "forward"), (Inverse, "inverse")] {
                assert_eq!(rows.next().ok_or(Invalid)?, format!("{n} {basis} {label}"));
                let expected = rows
                    .by_ref()
                    .take(n)
                    .map(str::parse::<Decimal>)
                    .collect::<Result<Vec<_>, _>>()?;
                assert_eq!(expected.len(), n);
                macro_rules! check {
                    ($($ty:ident),+) => {$({
                        type C=Complex<$ty>;
                        let mut data=(0..n as i64).map(|j|$ty::try_from(j*j%13-5+j%3)).collect::<Result<Vec<_>,_>>()?;
                        let mut manual=data.clone();
                        let sentinel=C::new($ty::INFINITY,$ty::ZERO);
                        let mut work=vec![sentinel;C::dct_scratch_len(n)?+1];
                        if basis=="dct" {
                            C::try_dct(&mut data,direction)?;
                            C::try_dct_with_scratch(&mut manual,direction,&mut work)?;
                        } else {
                            C::try_dst(&mut data,direction)?;
                            C::try_dst_with_scratch(&mut manual,direction,&mut work)?;
                        }
                        assert_eq!(work.last(),Some(&sentinel));
                        let tol=Decimal::new(1,$ty::DIGITS as i32-3);
                        for ((x,y),target) in data.into_iter().zip(manual).zip(&expected) {
                            assert_eq!(x.to_bits(),y.to_bits());
                            assert!((Decimal::from(x)-target).abs()<tol,
                                "{} {n} {basis} {label} {x} vs {target}",stringify!($ty));
                        }
                    })+};
                }
                check!(
                    Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
                );
            }
        }
    }
    assert_eq!(rows.next(), None);
    Ok(())
}
