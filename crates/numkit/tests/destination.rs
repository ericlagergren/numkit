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

#[test]
fn fused_once_and_full_width_cancellation() -> Test {
    const TWO: Fixed64<0> = Fixed64::from_raw(2);
    const V: (Dpd64, Status) = Dpd64::const_mul_add_from(
        TWO.const_operand(),
        Dpd128::ONE.const_operand(),
        Bid256::ONE.with_sign(true).const_operand(),
        Rounding::HalfEven,
    );
    assert_eq!(V, (Dpd64::ONE, Status::EMPTY));

    // The product lies exactly halfway at decimal64 precision. Rounding
    // first to decimal128 loses the addend that decides the tie.
    let x: Bid128 = "0.50000000000000025".parse()?;
    let y: Dpd128 = "2".parse()?;
    let z: Bid128 = "1E-40".parse()?;
    let r = Rounding::HalfEven;
    let direct =
        Bid64::const_mul_add_from(x.const_operand(), y.const_operand(), z.const_operand(), r);
    assert_eq!(
        direct,
        (
            "1.000000000000001".parse()?,
            Status::INEXACT | Status::ROUNDED
        )
    );
    let wide = x.mul_add_round(y, z, r).0;
    assert_eq!(
        Bid64::const_from_rounded(wide.const_operand(), r)?,
        Bid64::ONE
    );

    // (4·10^76 + 1)(4·10^76 - 1) - 16·10^152 = -1. Even decimal256
    // cannot retain the low digit of this 154-digit product on its own.
    let a = format!("4{}1", "0".repeat(75))
        .parse::<Fixed256<0>>()?
        .const_operand();
    let b = format!("3{}", "9".repeat(76))
        .parse::<Fixed256<0>>()?
        .const_operand();
    let c = "-16E152".parse::<Dpd256>()?.const_operand();
    for mode in MODES {
        assert_eq!(
            Bid32::const_mul_add_from(a, b, c, mode),
            (-Bid32::ONE, Status::EMPTY)
        );
        assert_eq!(
            Dpd256::const_mul_add_from(a, b, c, mode),
            (-Dpd256::ONE, Status::EMPTY)
        );
    }
    Ok(())
}

#[test]
fn fused_extreme_scales_and_specials() -> Test {
    use numkit::Scaled256;
    let tiny = Scaled256::from_i128(1, i32::MAX).const_operand();
    let huge = Scaled256::from_i128(-1, i32::MIN).const_operand();
    let inf = Dpd256::INFINITY.const_operand();
    let one = Dpd128::ONE.const_operand();
    let zero = Bid32::ZERO.const_operand();
    let r = Rounding::Ceiling;
    assert_eq!(
        Dpd64::const_mul_add_from(tiny, tiny, one, r),
        (
            "1.000000000000001".parse()?,
            Status::INEXACT | Status::ROUNDED
        )
    );
    assert_eq!(
        Dpd64::const_mul_add_from(tiny, inf, huge, r),
        (Dpd64::INFINITY, Status::EMPTY)
    );
    assert_eq!(
        Dpd64::const_mul_add_from(huge, huge, inf, r),
        (Dpd64::INFINITY, Status::EMPTY)
    );
    let q = "NaN12345678".parse::<Bid128>()?.const_operand();
    let s = "-sNaN98765432".parse::<Dpd256>()?.const_operand();
    let (n, flags) = Bid32::const_mul_add_from(q, one, s, r);
    assert_eq!(flags, Status::INVALID_OPERATION);
    assert!(n.is_nan() && !n.is_signaling() && n.is_sign_negative());
    assert_eq!(n.payload(), Some(765432));
    for (n, flags) in [
        Bid32::const_mul_add_from(huge, inf, inf, r),
        Bid32::const_mul_add_from(zero, inf, q, r),
    ] {
        assert!(n.is_nan());
        assert_eq!(flags, Status::INVALID_OPERATION);
    }
    Ok(())
}

#[test]
fn fused_same_format_bits_and_flags() {
    macro_rules! check {
        ($($t:ty),+) => {$({
            type T = $t;
            let inputs = [T::ONE, -T::ONE, T::MIN, T::MAX, T::MIN_POSITIVE_SUBNORMAL,
                T::ZERO, -T::ZERO, T::INFINITY, T::NAN, T::SNAN.with_sign(true)];
            for x in inputs {
                for y in inputs {
                    for z in inputs {
                        for mode in MODES {
                            let (a,b,c) = (x.const_operand(),y.const_operand(),z.const_operand());
                            let got = T::const_mul_add_from(a,b,c,mode);
                            let want = x.const_mul_add_round(y,z,mode);
                            assert_eq!((got.0.to_bits(), got.1), (want.0.to_bits(), want.1),
                                "{x} × {y} + {z} {mode:?} {got:?} {want:?}");
                        }
                    }
                }
            }
        })+};
    }
    check!(
        Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
    );
}

#[cfg(feature = "alloc")]
#[test]
fn fused_exact_decimal_reference() -> Test {
    use numkit::{Context, Decimal};
    // Vary encoding, precision and quantum independently. Exact decimal
    // multiplication and addition precede the sole destination rounding.
    macro_rules! input {
        ($e:expr) => {{
            let n = $e;
            (n.const_operand(), Decimal::from(n))
        }};
    }
    let values = [
        input!("1.0000000000000005".parse::<Bid128>()?),
        input!("1E-40".parse::<Dpd128>()?),
        input!("5E-399".parse::<Bid256>()?),
        input!("-1E-450".parse::<Dpd256>()?),
        input!("9.999999999999999E+384".parse::<Bid64>()?),
        input!("1E+500".parse::<Dpd96>()?),
        input!("-7.2500".parse::<Bid32>()?),
        input!(Dpd64::ZERO),
        input!("-0.000".parse::<Bid96>()?),
        input!(Fixed256::<0>::MIN),
        input!(Fixed256::<70>::MAX),
        input!(Dpd32::ONE),
    ];
    for (a, x) in &values {
        for (b, y) in &values {
            for (c, z) in &values {
                for mode in MODES {
                    let mut exact = Context::UNLIMITED.with_rounding(mode);
                    let product = exact.mul(x, y);
                    let sum = exact.add(&product, z);
                    assert_eq!(exact.status(), Status::EMPTY);
                    macro_rules! check {
                        ($cx:ident,$bid:ident,$dpd:ident) => {{
                            let mut cx = Context::$cx.with_rounding(mode);
                            let expected = cx.round(&sum);
                            let (bid, s) = $bid::const_mul_add_from(*a, *b, *c, mode);
                            let (dpd, t) = $dpd::const_mul_add_from(*a, *b, *c, mode);
                            for (v, flags) in [(Decimal::from(bid), s), (Decimal::from(dpd), t)] {
                                assert!(
                                    v.total_cmp(&expected).is_eq() && flags == cx.status(),
                                    "{} {x} × {y} + {z} {mode:?} {v} {flags:?} vs {expected} {:?}",
                                    stringify!($cx),
                                    cx.status()
                                );
                            }
                        }};
                    }
                    check!(DECIMAL32, Bid32, Dpd32);
                    check!(DECIMAL64, Bid64, Dpd64);
                    check!(DECIMAL96, Bid96, Dpd96);
                    check!(DECIMAL128, Bid128, Dpd128);
                    check!(DECIMAL256, Bid256, Dpd256);
                }
            }
        }
    }
    Ok(())
}
