//! Conditions on signed runtime-scale products, quotients and rescaling.
use numkit::{Compact64, ConversionError, Rounding, Scaled96, Scaled128, Scaled256, Status};

const EVEN: Rounding = Rounding::HalfEven;
const MODES: [Rounding; 10] = [
    EVEN,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Down,
    Rounding::Up,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
];

#[test]
fn const_reports() -> Result<(), ConversionError> {
    const X: Scaled128 = Scaled128::new(12000, 3);
    const Y: Scaled128 = Scaled128::new(5, 0);
    const Z: Scaled128 = Scaled128::new(7, 0);
    const REPORTS: [Result<(Scaled128, Status), ConversionError>; 5] = [
        X.rescale_with_status(1, EVEN),
        X.checked_mul_with_status(Y, EVEN),
        X.checked_div_with_status(Y, EVEN),
        X.checked_div_to_with_status(Y, 2, EVEN),
        X.checked_mul_div_to_with_status(Y, Z, 0, EVEN),
    ];
    let expected = [
        (120, 1, Status::ROUNDED),
        (60000, 3, Status::EMPTY),
        (2400, 3, Status::EMPTY),
        (240, 2, Status::ROUNDED),
        (9, 0, Status::ROUNDED | Status::INEXACT),
    ];
    for (report, expected) in REPORTS.into_iter().zip(expected) {
        let (z, flags) = report?;
        assert_eq!((z.raw(), z.scale(), flags), expected);
    }
    Ok(())
}

#[test]
fn precision_and_preferred_scale() -> Result<(), ConversionError> {
    macro_rules! check {
        ($ty:ty) => {{
            type T = $ty;
            let one = T::parse_quantum("1")?;
            let five = T::parse_quantum("5")?;
            let eight = T::parse_quantum("8")?;
            let third = T::parse_quantum("3")?;
            let a = T::parse_quantum("-12.000")?;
            let b = T::parse_quantum("1.0")?;
            let rounded = Status::ROUNDED;
            let lost = rounded | Status::INEXACT;
            let exact = Status::EMPTY;
            for (result, expected, flags) in [
                (a.rescale_with_status(2, EVEN), "-12.00", rounded),
                (a.rescale_with_status(5, EVEN), "-12.00000", exact),
                (a.checked_mul_with_status(b, EVEN), "-12.0000", exact),
                (a.checked_div_with_status(five, EVEN), "-2.400", exact),
                (a.checked_div_with_status(b, EVEN), "-12.00", exact),
                (
                    a.checked_div_to_with_status(five, 2, EVEN),
                    "-2.40",
                    rounded,
                ),
                (
                    a.checked_div_to_with_status(five, 4, EVEN),
                    "-2.4000",
                    exact,
                ),
                (one.checked_div_with_status(eight, EVEN), "0.125", exact),
                (one.checked_div_to_with_status(eight, 2, EVEN), "0.12", lost),
                (
                    a.checked_mul_div_to_with_status(b, five, 3, EVEN),
                    "-2.400",
                    rounded,
                ),
                (
                    a.checked_mul_div_to_with_status(five, b, 2, EVEN),
                    "-60.00",
                    exact,
                ),
            ] {
                let (value, actual) = result?;
                assert_eq!(
                    value.total_cmp(&T::parse_quantum(expected)?),
                    core::cmp::Ordering::Equal
                );
                assert_eq!(actual, flags);
            }
            for mode in MODES {
                let (q, flags) = one.checked_div_with_status(third, mode)?;
                assert_eq!(flags, lost);
                assert_eq!(
                    q.total_cmp(&one.checked_div(third, mode)?),
                    core::cmp::Ordering::Equal
                );
                for scale in [-1, 0, 1, 2, 3, 4] {
                    let (q, flags) = a.checked_div_to_with_status(five, scale, mode)?;
                    let expected = if scale < 1 {
                        lost
                    } else if scale < 3 {
                        rounded
                    } else {
                        exact
                    };
                    assert_eq!(flags, expected);
                    assert_eq!(
                        q.total_cmp(&a.checked_div_to(five, scale, mode)?),
                        core::cmp::Ordering::Equal
                    );
                }
            }
        }};
    }
    check!(Compact64);
    check!(Scaled96);
    check!(Scaled128);
    check!(Scaled256);
    Ok(())
}

#[test]
fn scale_limits_and_errors() -> Result<(), ConversionError> {
    macro_rules! check {
        ($ty:ty, $new:expr) => {{
            type T = $ty;
            let new: fn(i128, i32) -> T = $new;
            let (lo, hi) = (T::MIN_SCALE, T::MAX_SCALE);
            let tiny = new(1, hi);
            let huge = new(1, lo);
            let zero = new(0, hi);
            let one = new(1, 0);
            let lost = Status::ROUNDED | Status::INEXACT;
            for (value, flags) in [
                zero.rescale_with_status(lo, EVEN)?,
                zero.checked_mul_with_status(tiny, EVEN)?,
                zero.checked_div_with_status(huge, EVEN)?,
                zero.checked_div_to_with_status(one, lo, EVEN)?,
                zero.checked_mul_div_to_with_status(tiny, huge, lo, EVEN)?,
            ] {
                assert_eq!(value, T::ZERO);
                assert_eq!(flags, Status::EMPTY);
            }
            let (z, flags) = tiny.checked_mul_with_status(new(10, 1), EVEN)?;
            assert_eq!((z, flags), (tiny, Status::ROUNDED));
            let (z, flags) = huge.checked_mul_with_status(new(1, -1), EVEN)?;
            assert_eq!((z, flags), (new(10, lo), Status::EMPTY));
            assert_eq!(tiny.rescale_with_status(lo, EVEN)?, (T::ZERO, lost));
            assert_eq!(tiny.checked_mul_with_status(tiny, EVEN)?, (T::ZERO, lost));
            assert_eq!(tiny.checked_div_with_status(huge, EVEN)?, (T::ZERO, lost));
            assert_eq!(
                tiny.checked_mul_div_to_with_status(tiny, huge, lo, Rounding::Up)?,
                (huge, lost)
            );
            // Both sides of the exact equality use full-width products.
            for end in [T::MIN, T::MAX] {
                assert_eq!(
                    end.checked_mul_div_to_with_status(end, end, lo, EVEN)?,
                    (end, Status::EMPTY)
                );
                let full = end.checked_div_exact(huge)?;
                // A coefficient at the signed limit cannot grow. Multiplying
                // by ten removes one zero, multiplying by three loses value.
                let (tenfold, flags) = full.checked_mul_with_status(new(10, 0), EVEN)?;
                assert_eq!(tenfold.raw(), full.raw());
                assert_eq!((tenfold.scale(), flags), (-1, Status::ROUNDED));
                for mode in MODES {
                    let three = new(3, 0);
                    let (z, flags) = full.checked_mul_with_status(three, mode)?;
                    assert_eq!(
                        z.total_cmp(&full.checked_mul(three, mode)?),
                        core::cmp::Ordering::Equal
                    );
                    assert_eq!(flags, lost);
                }
            }
            for err in [
                huge.rescale_with_status(hi, EVEN),
                T::MIN.checked_mul_with_status(new(-1, 0), EVEN),
                huge.checked_div_with_status(tiny, EVEN),
                huge.checked_div_to_with_status(tiny, hi, EVEN),
                huge.checked_mul_div_to_with_status(huge, tiny, hi, EVEN),
            ] {
                assert_eq!(err, Err(ConversionError::Range));
            }
            for err in [
                one.checked_div_with_status(zero, EVEN),
                zero.checked_div_to_with_status(zero, hi, EVEN),
                zero.checked_mul_div_to_with_status(huge, zero, hi, EVEN),
            ] {
                assert_eq!(err, Err(ConversionError::DivisionByZero));
            }
        }};
    }
    check!(Compact64, |m, s| Compact64::new(m, s).unwrap());
    check!(Scaled96, |m, s| Scaled96::new(m, s).unwrap());
    check!(Scaled128, Scaled128::new);
    check!(Scaled256, Scaled256::from_i128);
    assert_eq!(
        Compact64::ZERO.rescale_with_status(128, EVEN),
        Err(ConversionError::Range)
    );
    Ok(())
}

#[test]
fn strip_zeros_on_either_side_of_a_wide_product() -> Result<(), ConversionError> {
    let a = Scaled256::parse_quantum(&format!("1.{}", "0".repeat(76)))?;
    let one = Scaled256::from_i128(1, 0);
    let (coarse, flags) = a.checked_mul_div_to_with_status(a, one, 0, EVEN)?;
    assert_eq!((coarse, coarse.scale(), flags), (one, 0, Status::ROUNDED));
    let (fine, flags) = one.checked_div_to_with_status(a, 76, EVEN)?;
    assert_eq!((fine, fine.scale(), flags), (one, 76, Status::EMPTY));
    Ok(())
}
