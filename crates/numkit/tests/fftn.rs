//! Multidimensional transforms, row-major order and direct high-precision sums.

use numkit::{
    Bid32, Bid64, Bid128, Complex, ConversionError,
    ConversionError::{Inexact, Invalid, NonFinite, Range},
    FftDirection::{Forward, Inverse},
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn checked_workspace() {
    type C = Complex<Bid32>;
    for shape in [&[][..], &[0], &[1, 0, 2], &[usize::MAX, 0]] {
        assert_eq!(C::fftn_scratch_len(shape), Err(Invalid));
    }
    for (shape, need) in [
        (&[1][..], 0),
        (&[1, 1, 1], 0),
        (&[4, 1], 0),
        (&[1, 3, 1], 16),
        (&[2, 4], 2),
        (&[4, 2], 4),
        (&[3, 4], 19),
        (&[4, 3], 16),
        (&[2, 3, 5], 32),
        (&[3, 5, 2], 37),
        (&[1, 3, 1, 4, 1, 2, 1], 19),
    ] {
        assert_eq!(C::fftn_scratch_len(shape), Ok(need), "{shape:?}");
    }
    assert_eq!(C::fftn_scratch_len(&[2, 1 << 24]), Err(Inexact));
    // The product need not fit the component if the axis lengths do.
    assert_eq!(C::fftn_scratch_len(&[4096, 4096]), Ok(4096));
    for shape in [[usize::MAX, 2], [1usize << (usize::BITS - 5), 2]] {
        assert_eq!(Complex::<Bid128>::fftn_scratch_len(&shape), Err(Range));
    }
}

#[test]
fn preflight_is_atomic() {
    let good = Complex::new(Bid64::ONE, Bid64::ZERO);
    let bad = Complex::new(Bid64::ZERO, Bid64::INFINITY);
    let mut data = [good; 6];
    let mut work = [bad; 19];
    for shape in [&[][..], &[6, 0], &[3, 3], &[1, 1], &[2, 2, 2]] {
        assert_eq!(
            Complex::try_fftn_with_scratch(&mut data, shape, Forward, &mut work),
            Err(Invalid)
        );
        #[cfg(feature = "alloc")]
        assert_eq!(Complex::try_fftn(&mut data, shape, Forward), Err(Invalid));
    }
    assert_eq!(
        Complex::try_fftn_with_scratch(&mut data, &[3, 2], Forward, &mut work[..18]),
        Err(Range)
    );
    assert_eq!(data, [good; 6]);
    data[5] = bad;
    let previous = data;
    assert_eq!(
        Complex::try_fftn_with_scratch(&mut data, &[3, 2], Inverse, &mut work),
        Err(NonFinite)
    );
    #[cfg(feature = "alloc")]
    assert_eq!(
        Complex::try_fftn(&mut data, &[3, 2], Inverse),
        Err(NonFinite)
    );
    assert_eq!(data, previous);
    assert_eq!(work, [bad; 19]);
}

#[test]
fn quarter_turn_phase_and_signed_singleton() -> Test {
    let z = Complex::new(Bid64::ZERO, Bid64::ZERO);
    let x = Complex::new(Bid64::ONE, Bid64::ZERO);
    let i = Complex::new(Bid64::ZERO, Bid64::ONE);
    let bad = Complex::new(Bid64::INFINITY, Bid64::ZERO);
    let mut work = [bad; 5];
    let mut single = [-z];
    Complex::try_fftn_with_scratch(&mut single, &[1, 1, 1], Inverse, &mut work)?;
    assert_eq!(single[0].re.to_bits(), (-z).re.to_bits());
    assert_eq!(single[0].im.to_bits(), (-z).im.to_bits());
    assert_eq!(work, [bad; 5]);
    let mut data = [z; 8];
    data[5] = x;
    let initial = data;
    Complex::try_fftn_with_scratch(&mut data, &[2, 1, 4], Forward, &mut work)?;
    assert_eq!(data, [x, -i, -x, i, -x, i, x, -i]);
    Complex::try_fftn_with_scratch(&mut data, &[2, 4], Inverse, &mut work)?;
    assert_eq!(data, initial);
    assert_eq!(work[2..], [bad; 3]);
    Ok(())
}

#[test]
fn strided_bluestein_round_trip() -> Test {
    let bad = Complex::new(Bid128::INFINITY, Bid128::ZERO);
    let mut work = [bad; 40];
    let tol: Bid128 = "1e-29".parse()?;
    let mut input = [bad; 30];
    for (i, v) in input.iter_mut().enumerate() {
        let i = i as i64;
        *v = Complex::new(
            Bid128::try_from(i * i % 13 - 5)?,
            Bid128::try_from(i * 7 % 17 - 8)?,
        );
    }
    let mut data = input;
    Complex::try_fftn_with_scratch(&mut data, &[3, 5, 2], Forward, &mut work)?;
    Complex::try_fftn_with_scratch(&mut data, &[3, 5, 2], Inverse, &mut work)?;
    for (x, y) in data.iter().zip(input) {
        assert!((x.re - y.re).abs() < tol && (x.im - y.im).abs() < tol);
    }
    assert_eq!(work[37..], [bad; 3]);
    Ok(())
}

#[test]
fn overflow_and_inverse_extremes() -> Result<(), ConversionError> {
    let large = Complex::new(Bid32::MAX, Bid32::ZERO);
    let tiny = Complex::new(Bid32::MIN_POSITIVE_SUBNORMAL, Bid32::ZERO);
    let zero = Complex::new(Bid32::ZERO, Bid32::ZERO);
    for v in [large, tiny] {
        let mut data = [v; 4];
        Complex::try_fftn_with_scratch(&mut data, &[2, 2], Inverse, &mut [zero; 2])?;
        assert_eq!(data, [v, zero, zero, zero]);
    }
    // Contiguous rows fit, but summing the first column overflows.
    let mut data = [large, zero, large, zero];
    let mut work = [zero; 3];
    assert_eq!(
        Complex::try_fftn_with_scratch(&mut data, &[2, 2], Forward, &mut work),
        Err(Range)
    );
    assert_eq!(work[2], zero);
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn both_directions_against_direct_acb_sums() -> Test {
    use numkit::{Bid96, Bid256, Decimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256};
    let mut rows = include_str!("fftn.txt").lines();
    for shape in [&[2, 3, 5][..], &[3, 5, 2], &[3, 4], &[2, 1, 3, 2]] {
        let len = shape.iter().product::<usize>();
        for (direction, label) in [(Forward, "forward"), (Inverse, "inverse")] {
            let dimensions = shape
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(" ");
            assert_eq!(rows.next().ok_or(Invalid)?, format!("{dimensions} {label}"));
            let expected = rows
                .by_ref()
                .take(len)
                .flat_map(str::split_whitespace)
                .map(str::parse::<Decimal>)
                .collect::<Result<Vec<_>, _>>()?;
            assert_eq!(expected.len(), len * 2);
            macro_rules! check {
                ($($ty:ident),+) => {$({
                    let mut data=Vec::new();
                    for j in 0..len as i64 {
                        data.push(Complex::new(
                            $ty::try_from(j*j%11-5)?,
                            $ty::try_from(j*3%7-3)?,
                        ));
                    }
                    let mut other=data.clone();
                    Complex::try_fftn(&mut data,shape,direction)?;
                    let n=Complex::<$ty>::fftn_scratch_len(shape)?;
                    let mut work=vec![data[0];n];
                    Complex::try_fftn_with_scratch(&mut other,shape,direction,&mut work)?;
                    let tol=Decimal::new(1,$ty::DIGITS as i32-3);
                    let actual=data.iter().flat_map(|z|[z.re,z.im]);
                    let manual=other.iter().flat_map(|z|[z.re,z.im]);
                    for ((x,y),target) in actual.zip(manual).zip(&expected) {
                        assert_eq!(x.to_bits(),y.to_bits());
                        assert!((Decimal::from(x)-target).abs()<tol,
                            "{} {shape:?} {label} {x} vs {target}",stringify!($ty));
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
