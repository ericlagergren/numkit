//! Arithmetic that chooses the result encoding independently of the sources.

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Fixed64, Fixed256,
    Rounding, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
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
fn one_rounding_and_mixed_formats() -> Test {
    let x: Bid128 = "1.0000000000000005".parse()?;
    let y: Dpd128 = "1E-40".parse()?;
    let (z, status) =
        Bid64::const_add_from(x.const_operand(), y.const_operand(), Rounding::HalfEven);
    assert_eq!(z, "1.000000000000001".parse()?);
    assert_eq!(status, Status::INEXACT | Status::ROUNDED);
    // Rounding first to decimal128 would remove the deciding digit.
    let wide = x.add_round(y, Rounding::HalfEven).0;
    assert_eq!(
        Bid64::const_from_rounded(wide.const_operand(), Rounding::HalfEven)?,
        Bid64::ONE
    );

    const A: Fixed64<2> = Fixed64::from_raw(125);
    const RESULT: (Dpd32, Status) = Dpd32::const_sub_from(
        A.const_operand(),
        Bid256::ONE.const_operand(),
        Rounding::Floor,
    );
    assert_eq!(RESULT, ("0.25".parse()?, Status::EMPTY));
    const PRODUCT: (Bid128, Status) = Bid128::const_mul_from(
        A.const_operand(),
        Dpd32::ONE.const_operand(),
        Rounding::Ceiling,
    );
    assert_eq!(PRODUCT, ("1.25".parse()?, Status::EMPTY));
    Ok(())
}

#[test]
fn specials_use_their_original_classification() -> Test {
    let r = Rounding::HalfEven;
    let inf = Dpd256::INFINITY.const_operand();
    let zero = Bid128::ZERO.const_operand();
    let tiny = Bid256::MIN_POSITIVE_SUBNORMAL.const_operand();
    let huge = Bid256::MAX.with_sign(true).const_operand();
    assert_eq!(
        Bid32::const_mul_from(tiny, inf, r),
        (Bid32::INFINITY, Status::EMPTY)
    );
    assert_eq!(
        Dpd32::const_add_from(inf, huge, r),
        (Dpd32::INFINITY, Status::EMPTY)
    );
    assert_eq!(
        Bid32::const_mul_from(huge, inf, r),
        (Bid32::NEG_INFINITY, Status::EMPTY)
    );
    for (x, flags) in [
        Dpd64::const_mul_from(zero, inf, r),
        Dpd64::const_sub_from(inf, inf, r),
    ] {
        assert!(x.is_nan());
        assert_eq!(flags, Status::INVALID_OPERATION);
    }
    let q: Dpd128 = "-NaN12345678".parse()?;
    let s: Bid128 = "sNaN98765432".parse()?;
    let (x, flags) = Dpd32::const_add_from(q.const_operand(), s.const_operand(), r);
    assert_eq!(flags, Status::INVALID_OPERATION);
    assert!(x.is_nan() && !x.is_signaling());
    assert_eq!(x.payload(), Some(765432));
    let (x, flags) = Bid32::const_sub_from(zero, q.const_operand(), r);
    assert_eq!(flags, Status::EMPTY);
    assert!(x.is_sign_negative());
    assert_eq!(x.payload(), Some(345678));
    Ok(())
}

#[test]
fn same_format_kernels_agree() {
    macro_rules! check {
        ($($t:ty),+) => {$({
            type T = $t;
            let inputs = [T::ONE,T::MIN,T::MAX,T::MIN_POSITIVE_SUBNORMAL,T::ZERO,
                T::ZERO.with_sign(true), T::INFINITY,T::NAN,T::SNAN.with_sign(true)];
            for x in inputs {
                for y in inputs {
                    for mode in MODES {
                        let (a,b) = (x.const_operand(), y.const_operand());
                        for (got,want) in [
                            (T::const_add_from(a,b,mode),x.const_add_round(y,mode)),
                            (T::const_sub_from(a,b,mode),x.const_sub_round(y,mode)),
                            (T::const_mul_from(a,b,mode),x.const_mul_round(y,mode)),
                        ] {
                            assert_eq!((got.0.to_bits(),got.1),(want.0.to_bits(),want.1),
                                "{x} {y} {mode:?} {got:?} {want:?}");
                        }
                    }
                }
            }
        })+};
    }
    check!(
        Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
    );
    let (p, flags) = Bid256::const_mul_from(
        Fixed256::<0>::MIN.const_operand(),
        Fixed256::<0>::MIN.const_operand(),
        Rounding::HalfEven,
    );
    assert!(p.is_finite() && !p.is_sign_negative());
    assert!(flags.contains(Status::INEXACT));
}

#[cfg(feature = "alloc")]
#[test]
fn direct_decimal64_reference() -> Test {
    use numkit::{Context, Decimal};
    let numbers = [
        "1.0000000000000005",
        "1E-40",
        "-1E-80",
        "0.00",
        "-0.000",
        "9.99E+384",
        "1E-398",
        "5E-399",
        "-7.25",
        "3.7000",
        "1.000000000000000499999999999999999",
        "-9.999999999999999999999999999999999E+401",
        "1E-450",
        "1E+500",
    ];
    for x in numbers {
        for y in numbers {
            let a = x.parse::<Bid128>()?.const_operand();
            let b = y.parse::<Dpd128>()?.const_operand();
            let (u, v) = (x.parse::<Decimal>()?, y.parse::<Decimal>()?);
            for mode in MODES {
                let mut cx = Context::DECIMAL64.with_rounding(mode);
                let check = |(z, flags): (Bid64, Status), want: Decimal, expected: Status| {
                    assert!(
                        Decimal::from(z).total_cmp(&want).is_eq(),
                        "{x} {y} {mode:?} {z} != {want}"
                    );
                    assert_eq!(flags, expected, "{x} {y} {mode:?}");
                };
                check(
                    Bid64::const_add_from(a, b, mode),
                    cx.add(&u, &v),
                    cx.clear_status(),
                );
                check(
                    Bid64::const_sub_from(a, b, mode),
                    cx.sub(&u, &v),
                    cx.clear_status(),
                );
                check(
                    Bid64::const_mul_from(a, b, mode),
                    cx.mul(&u, &v),
                    cx.clear_status(),
                );
            }
        }
    }
    Ok(())
}
