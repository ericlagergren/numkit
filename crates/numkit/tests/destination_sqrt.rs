//! Direct square roots from bounded sources to a chosen decimal format.
use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Fixed64, Rounding,
    Scaled256, Status,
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
fn preferred_quantum_and_double_rounding() -> Test {
    const ROOT: (Dpd64, Status) = Dpd64::const_sqrt_from(
        Fixed64::<3>::from_raw(2250).const_operand(),
        Rounding::HalfEven,
    );
    assert_eq!(ROOT.0.to_bits(), "1.50".parse::<Dpd64>()?.to_bits());
    assert_eq!(ROOT.1, Status::EMPTY);
    let x = "-0.000".parse::<Dpd256>()?;
    let (zero, flags) = Bid32::const_sqrt_from(x.const_operand(), Rounding::Floor);
    assert_eq!(zero.to_bits(), "-0.00".parse::<Bid32>()?.to_bits());
    assert_eq!(flags, Status::EMPTY);

    // One decimal128 unit above the square of a decimal64 midpoint.
    let x = "1.000000000000001000000000000000251".parse::<Dpd128>()?;
    let r = Rounding::HalfEven;
    assert_eq!(
        Bid64::const_sqrt_from(x.const_operand(), r),
        (
            "1.000000000000001".parse()?,
            Status::INEXACT | Status::ROUNDED
        )
    );
    assert_eq!(
        Bid64::const_from_rounded(x.sqrt().const_operand(), r)?,
        Bid64::ONE
    );
    Ok(())
}

#[test]
fn squared_midpoints_and_neighbors() -> Test {
    // The decimal64 neighbors have coefficients n and n+1 at 10^-15.
    // Compare the radicand with (10n+5)^2 × 10^-32 using integers.
    for n in 1_000_000_000_000_000_i128..1_000_000_000_000_100 {
        for delta in [-1, 0, 1] {
            let a = (10 * n + 5).pow(2) + delta;
            let x = format!("{a}E-32").parse::<Dpd128>()?.const_operand();
            for r in MODES {
                let up = match r {
                    Rounding::HalfEven => delta > 0 || (delta == 0 && n % 2 != 0),
                    Rounding::HalfUp | Rounding::HalfCeiling => delta >= 0,
                    Rounding::HalfDown | Rounding::HalfFloor => delta > 0,
                    Rounding::Floor | Rounding::Down => false,
                    Rounding::Ceiling | Rounding::Up => true,
                    Rounding::ZeroFiveUp => n % 5 == 0,
                };
                let want = format!("{}E-15", n + i128::from(up)).parse::<Bid64>()?;
                let (z, flags) = Bid64::const_sqrt_from(x, r);
                assert_eq!(z.to_bits(), want.to_bits(), "{n} {delta} {r:?}");
                assert_eq!(flags, Status::INEXACT | Status::ROUNDED);
            }
        }
    }
    Ok(())
}

#[test]
fn subnormal_ties_extreme_scales_and_specials() -> Test {
    let r = Rounding::HalfEven;
    for (a, want) in [
        ("24E-798", Bid64::ZERO),
        ("25E-798", Bid64::ZERO),
        ("26E-798", Bid64::MIN_POSITIVE_SUBNORMAL),
    ] {
        let x = a.parse::<Bid128>()?;
        let (z, f) = Bid64::const_sqrt_from(x.const_operand(), r);
        assert_eq!(z, want);
        assert!(f.contains(Status::UNDERFLOW | Status::INEXACT));
    }
    let tiny = Scaled256::from_i128(1, i32::MAX).const_operand();
    let huge = Scaled256::from_i128(1, i32::MIN).const_operand();
    let (z, f) = Dpd256::const_sqrt_from(tiny, Rounding::Ceiling);
    assert_eq!(z, Dpd256::MIN_POSITIVE_SUBNORMAL);
    assert!(f.contains(Status::UNDERFLOW | Status::INEXACT));
    let (z, f) = Dpd256::const_sqrt_from(huge, r);
    assert_eq!(z, Dpd256::INFINITY);
    assert!(f.contains(Status::OVERFLOW | Status::INEXACT));
    let negative = (-Bid256::MIN_POSITIVE_SUBNORMAL).const_operand();
    let (z, f) = Dpd32::const_sqrt_from(negative, r);
    assert!(z.is_nan());
    assert_eq!(f, Status::INVALID_OPERATION);
    let s = "-sNaN98765432".parse::<Dpd256>()?.const_operand();
    let (z, f) = Bid32::const_sqrt_from(s, r);
    assert_eq!(z.payload(), Some(765432));
    assert!(z.is_sign_negative() && !z.is_signaling());
    assert_eq!(f, Status::INVALID_OPERATION);
    Ok(())
}

#[test]
fn same_format_bits_and_flags() {
    macro_rules! check {
        ($($t:ty),+) => {$({
            type T = $t;
            let inputs = [T::ONE,-T::ONE,T::MIN,T::MAX,T::MIN_POSITIVE_SUBNORMAL,
                T::MIN_POSITIVE,T::ZERO,-T::ZERO,T::INFINITY,T::NEG_INFINITY,T::NAN,-T::SNAN];
            for x in inputs {
                for r in MODES {
                    let got = T::const_sqrt_from(x.const_operand(),r);
                    let want = x.sqrt_round(r);
                    assert_eq!((got.0.to_bits(),got.1),(want.0.to_bits(),want.1),
                        "{x} {r:?} {got:?} {want:?}");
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
fn direct_decimal_reference() -> Test {
    use numkit::{Context, Decimal, Fixed256, UFixed128};
    macro_rules! input {
        ($e:expr) => {{
            let v = $e;
            (v.const_operand(), Decimal::from(v))
        }};
    }
    let inputs = [
        input!("1.000000000000001000000000000000251".parse::<Bid128>()?),
        input!("2.0000".parse::<Dpd128>()?),
        input!("100E-798".parse::<Bid128>()?),
        input!("25E-798".parse::<Dpd128>()?),
        input!(Bid256::MIN_POSITIVE_SUBNORMAL),
        input!(Dpd256::MAX),
        input!(Dpd96::MIN_POSITIVE),
        input!(Bid64::MAX),
        input!(Bid96::MAX),
        input!("7.2500".parse::<Bid32>()?),
        input!(Dpd64::ONE),
        input!("-0.000".parse::<Dpd32>()?),
        input!(Fixed256::<0>::MAX),
        input!(Fixed256::<69>::MAX),
        input!(UFixed128::<15>::MAX),
        input!(Scaled256::from_i128(3, -111)),
        input!(Scaled256::from_i128(2, i32::MAX)),
        input!(Scaled256::from_i128(4, i32::MIN)),
    ];
    for (a, x) in inputs {
        for r in MODES {
            macro_rules! check {
                ($cx:ident,$bid:ident,$dpd:ident) => {{
                    let mut cx = Context::$cx;
                    let expected = cx.sqrt_round(&x, r);
                    let (bid, s) = $bid::const_sqrt_from(a, r);
                    let (dpd, t) = $dpd::const_sqrt_from(a, r);
                    for (v, flags) in [(Decimal::from(bid), s), (Decimal::from(dpd), t)] {
                        assert!(
                            v.total_cmp(&expected).is_eq() && flags == cx.status(),
                            "{} {x} {r:?} {v} {flags:?} vs {expected} {:?}",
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
    Ok(())
}
