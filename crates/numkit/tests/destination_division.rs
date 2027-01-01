//! Single rounding of mixed-width quotients, including exact source quanta.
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
fn direct_rounding_and_preferred_quantum() -> Test {
    const Q: (Dpd64, Status) = Dpd64::const_div_from(
        Fixed64::<3>::from_raw(1000).const_operand(),
        Fixed64::<0>::from_raw(4).const_operand(),
        Rounding::HalfEven,
    );
    assert_eq!(Q.0.to_bits(), "0.250".parse::<Dpd64>()?.to_bits());
    assert_eq!(Q.1, Status::EMPTY);

    // x/y = 1 + 10^18 / (2·10^33 - 1), just above a decimal64 tie.
    let x = "2000000000000000999999999999999999".parse::<Bid128>()?;
    let y = "1999999999999999999999999999999999".parse::<Dpd128>()?;
    let r = Rounding::HalfEven;
    let q = Bid64::const_div_from(x.const_operand(), y.const_operand(), r);
    assert_eq!(
        q,
        (
            "1.000000000000001".parse()?,
            Status::INEXACT | Status::ROUNDED
        )
    );
    let wide = x.div_round(y, r).0;
    assert_eq!(
        Bid64::const_from_rounded(wide.const_operand(), r)?,
        Bid64::ONE
    );

    // The two input exponents also determine the scale of an exact zero.
    let x = "-0.0000".parse::<Dpd256>()?;
    let y = "0.50".parse::<Bid32>()?;
    let (zero, flags) = Dpd96::const_div_from(x.const_operand(), y.const_operand(), r);
    assert_eq!(zero.to_bits(), "-0.00".parse::<Dpd96>()?.to_bits());
    assert_eq!(flags, Status::EMPTY);
    Ok(())
}

#[test]
fn extreme_scale_differences_and_special_sources() -> Test {
    let r = Rounding::HalfEven;
    let x = Scaled256::from_i128(1, i32::MAX).const_operand();
    let y = Scaled256::from_i128(-1, i32::MIN).const_operand();
    let (z, f) = Bid32::const_div_from(y, x, r);
    assert_eq!(z, Bid32::NEG_INFINITY);
    assert_eq!(f, Status::OVERFLOW | Status::INEXACT | Status::ROUNDED);
    let (z, f) = Bid32::const_div_from(x, y, r);
    assert!(z.is_zero() && z.is_sign_negative());
    assert!(f.contains(Status::UNDERFLOW | Status::INEXACT | Status::ROUNDED));
    let (z, f) = Bid32::const_div_from(x, y, Rounding::Floor);
    assert_eq!(z, -Bid32::MIN_POSITIVE_SUBNORMAL);
    assert!(f.contains(Status::UNDERFLOW | Status::INEXACT | Status::ROUNDED));
    let neg_zero = Dpd128::ZERO.with_sign(true).const_operand();
    assert_eq!(
        Dpd32::const_div_from(x, neg_zero, r),
        (Dpd32::NEG_INFINITY, Status::DIVISION_BY_ZERO)
    );
    let (z, f) = Dpd32::const_div_from(y, Bid256::INFINITY.const_operand(), r);
    assert!(z.is_zero() && z.is_sign_negative());
    assert_eq!(f, Status::CLAMPED);
    let q = "NaN12345678".parse::<Dpd256>()?.const_operand();
    let s = "-sNaN98765432".parse::<Bid128>()?.const_operand();
    let (z, f) = Dpd32::const_div_from(q, s, r);
    assert_eq!(f, Status::INVALID_OPERATION);
    assert!(z.is_nan() && z.is_sign_negative() && !z.is_signaling());
    assert_eq!(z.payload(), Some(765432));
    Ok(())
}

#[test]
fn same_format_bits_and_status() {
    macro_rules! check {
        ($($t:ty),+) => {$({
            type T = $t;
            let inputs = [T::ONE,-T::ONE,T::MIN,T::MAX,T::MIN_POSITIVE_SUBNORMAL,
                T::MIN_POSITIVE,T::ZERO,-T::ZERO,T::INFINITY,T::NEG_INFINITY,T::NAN,-T::SNAN];
            for x in inputs {
                for y in inputs {
                    for r in MODES {
                        let got = T::const_div_from(x.const_operand(),y.const_operand(),r);
                        let want = x.const_div_round(y,r);
                        assert_eq!((got.0.to_bits(),got.1),(want.0.to_bits(),want.1),
                            "{x} / {y} {r:?} {got:?} {want:?}");
                    }
                }
            }
        })+};
    }
    check!(
        Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
    );
}

#[cfg(all(feature = "apd", feature = "apr"))]
#[test]
fn exact_ratios_and_context_flags() -> Test {
    use numkit::{Context, Decimal, Fixed256, UFixed128};
    macro_rules! input {
        ($e:expr) => {{
            let v = $e;
            (v.const_operand(), Decimal::from(v))
        }};
    }
    let inputs = [
        input!("1.0000000000000005".parse::<Bid128>()?),
        input!("2.0000".parse::<Dpd128>()?),
        input!("1E-398".parse::<Bid256>()?),
        input!("5.0000000000000000000000000000000001E-399".parse::<Dpd256>()?),
        input!("-1E-450".parse::<Dpd96>()?),
        input!("9.999999999999999E+384".parse::<Bid64>()?),
        input!("1E+500".parse::<Bid96>()?),
        input!("-7.2500".parse::<Bid32>()?),
        input!(Dpd64::ONE),
        input!("-0.000".parse::<Dpd32>()?),
        input!(Fixed256::<0>::MIN),
        input!(Fixed256::<70>::MAX),
        input!(UFixed128::<15>::MAX),
        input!(Scaled256::from_i128(3, 0)),
    ];
    for (a, x) in &inputs {
        for (b, y) in &inputs {
            if y.is_zero() {
                continue;
            }
            let ratio = x.to_rational()? / y.to_rational()?;
            for r in MODES {
                macro_rules! check {
                    ($cx:ident,$bid:ident,$dpd:ident) => {{
                        let mut cx = Context::$cx.with_rounding(r);
                        let expected = cx.div(x, y);
                        // Reduction to a rational forgets the preferred exponent
                        // and sign of zero. Compare the numeric value first.
                        assert_eq!(
                            expected,
                            ratio.to_decimal(&mut Context::$cx.with_rounding(r))
                        );
                        let (bid, s) = $bid::const_div_from(*a, *b, r);
                        let (dpd, t) = $dpd::const_div_from(*a, *b, r);
                        for (v, flags) in [(Decimal::from(bid), s), (Decimal::from(dpd), t)] {
                            assert!(
                                v.total_cmp(&expected).is_eq() && flags == cx.status(),
                                "{} {x} / {y} {r:?} {v} {flags:?} vs {expected} {:?}",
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
    Ok(())
}
