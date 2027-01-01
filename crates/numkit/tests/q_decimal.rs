//! Direct conversion between binary fixed-point and decimal values.
use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64,
    ConversionError::{Inexact, NonFinite, Range},
    DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128,
    Fixed256, Numeric, Rational128, Rational256, Rounding, Scaled96, Scaled128, Scaled256, Status,
    binary_fixed::{FractionalBits, Q64, UQ64},
};
type Test = Result<(), Box<dyn std::error::Error>>;
const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Up,
    Rounding::Down,
    Rounding::Ceiling,
    Rounding::Floor,
    Rounding::ZeroFiveUp,
];

#[test]
fn const_and_bounded_formats() -> Test {
    const RAW: Result<Q64<8>, numkit::ConversionError> = Fixed32::<1>::from_raw(-15).to_q64_exact();
    const BACK: Result<(Fixed64<1>, Status), numkit::ConversionError> =
        Fixed64::from_q64_round(Q64::<8>::from_raw(-384), Rounding::HalfEven);
    assert_eq!(RAW?.raw(), -384);
    assert_eq!(BACK?.0.raw(), -15);
    macro_rules! formats{
        ($($t:ty),+) => {$(
            let a=<$t>::parse_exact("1.5")?;
            assert_eq!(a.to_q64_exact::<8>()?.raw(),384);
            assert_eq!(a.to_uq64_exact::<8>()?.raw(),384);
            assert_eq!(<$t>::from_uq64_round(UQ64::<8>::from_raw(384),Rounding::HalfEven)?.0,a);
            assert_eq!(<$t>::from_q64_round(Q64::<8>::from_raw(384),Rounding::HalfEven)?.0,a);
        )+};
    }
    formats!(Bid32,Bid64,Bid96,Bid128,Bid256,Dpd32,Dpd64,Dpd96,Dpd128,Dpd256,
    Fixed32<1>,Fixed64<1>,Fixed96<1>,Fixed128<1>,Fixed256<1>,Numeric<12,1>,
    Compact64,Scaled96,Scaled128,Scaled256,DotNetDecimal);
    Ok(())
}

#[test]
fn every_mode_matches_rational_rounding() -> Test {
    fn check<const F: u8>() -> Test
    where
        (): FractionalBits<F>,
    {
        for n in [
            i64::MIN,
            -30001,
            -12500,
            -101,
            -1,
            0,
            1,
            5,
            250,
            3125,
            5000,
            12500,
            30001,
            i64::MAX,
        ] {
            let x = Fixed64::<4>::from_raw(n);
            let r = Rational128::new(i128::from(n), 10000)?;
            let q = Q64::<F>::from_raw(n);
            let u = UQ64::<F>::from_raw(n.unsigned_abs());
            let qr = Rational256::from(Rational128::from(q));
            let ur = Rational256::from(Rational128::from(u));
            for mode in MODES {
                assert_eq!(
                    x.to_q64_round::<F>(mode),
                    Q64::<F>::from_rational_round(r, mode)
                );
                assert_eq!(
                    x.to_uq64_round::<F>(mode),
                    UQ64::<F>::from_rational_round(r, mode)
                );
                let actual = Fixed64::<3>::from_q64_round(q, mode);
                let expected = Fixed64::<3>::from_rational_round(qr, mode);
                assert_eq!(
                    actual.map(|(v, s)| (v, s.contains(Status::INEXACT))),
                    expected.map(|(v, s)| (v, s.contains(Status::INEXACT)))
                );
                assert_eq!(
                    Bid32::from_uq64_round(u, mode)?.0,
                    Bid32::from_rational_round(ur, mode)?.0
                );
            }
        }
        Ok(())
    }
    check::<0>()?;
    check::<1>()?;
    check::<3>()?;
    check::<17>()?;
    check::<32>()?;
    check::<63>()?;
    check::<64>()
}

#[test]
fn range_checks_follow_rounding() -> Test {
    let u = Bid256::parse_exact("18446744073709551615.5")?;
    assert_eq!(u.to_uq64_round::<0>(Rounding::Floor)?.0, UQ64::MAX);
    assert_eq!(u.to_uq64_exact::<0>(), Err(Range));
    let s = Bid256::parse_exact("-9223372036854775808.5")?;
    assert_eq!(s.to_q64_round::<0>(Rounding::HalfEven)?.0, Q64::MIN);
    assert_eq!(s.to_q64_exact::<0>(), Err(Inexact));
    assert_eq!(s.to_q64_round::<0>(Rounding::Floor), Err(Range));
    assert_eq!(Bid64::NAN.to_q64_exact::<8>(), Err(NonFinite));
    assert_eq!(Dpd64::INFINITY.to_uq64_exact::<0>(), Err(NonFinite));
    assert_eq!(Bid256::MAX.to_q64_round::<0>(Rounding::Down), Err(Range));
    let tiny = Bid256::parse_exact("-1e-1000")?;
    assert_eq!(tiny.to_uq64_round::<64>(Rounding::Ceiling)?.0, UQ64::ZERO);
    assert_eq!(tiny.to_uq64_round::<64>(Rounding::Floor), Err(Range));
    assert_eq!(tiny.to_q64_round::<64>(Rounding::Floor)?.0.raw(), -1);
    assert_eq!(
        Dpd32::parse_exact("-0.0")?.to_uq64_exact::<64>()?,
        UQ64::ZERO
    );
    Ok(())
}

#[test]
fn full_width_endpoints_round_trip() -> Test {
    fn check<const F: u8>() -> Test
    where
        (): FractionalBits<F>,
    {
        for raw in [0, 1, 1 << 63, (1 << 63) - 1, u64::MAX - 1, u64::MAX] {
            let x = UQ64::<F>::from_raw(raw);
            let y = Q64::<F>::from_raw(raw as i64);
            let (a, sa) = Bid256::from_uq64_round(x, Rounding::HalfEven)?;
            let (b, sb) = Dpd256::from_q64_round(y, Rounding::HalfEven)?;
            assert!(!sa.contains(Status::INEXACT) && !sb.contains(Status::INEXACT));
            assert_eq!(a.to_uq64_exact::<F>()?, x);
            assert_eq!(b.to_q64_exact::<F>()?, y);
            #[cfg(all(feature = "apd", feature = "apr"))]
            {
                use numkit::{Decimal, Rational};
                let dx = Decimal::from(x);
                let dy = Decimal::from(y);
                assert_eq!(dx.to_uq64_exact::<F>()?, x);
                assert_eq!(dy.to_q64_exact::<F>()?, y);
                assert_eq!(dx.to_rational()?, Rational::from(Rational128::from(x)));
                assert_eq!(dy.to_rational()?, Rational::from(Rational128::from(y)));
            }
        }
        Ok(())
    }
    check::<0>()?;
    check::<32>()?;
    check::<63>()?;
    check::<64>()
}

#[cfg(feature = "apd")]
#[test]
fn promoted_values_near_half_a_binary_unit() -> Test {
    use numkit::Decimal;
    let midpoint = Decimal::from(UQ64::<64>::from_raw(1)).checked_div_exact(&Decimal::from(2))?;
    let mut cx = numkit::Context::UNLIMITED;
    let just_above = cx.add(&midpoint, &Decimal::new(1, 10000));
    let just_below = cx.sub(&midpoint, &Decimal::new(1, 10000));
    assert!(just_below < midpoint && midpoint < just_above);
    assert_eq!(midpoint.to_q64_round::<64>(Rounding::HalfEven)?.0.raw(), 0);
    assert_eq!(
        just_below.to_q64_round::<64>(Rounding::HalfEven)?.0.raw(),
        0
    );
    assert_eq!(
        just_above.to_q64_round::<64>(Rounding::HalfEven)?.0.raw(),
        1
    );
    let wide = format!("18446744073709551615.{}1", "0".repeat(2048)).parse::<Decimal>()?;
    assert_eq!(wide.to_uq64_round::<0>(Rounding::Down)?.0, UQ64::MAX);
    assert_eq!(wide.to_uq64_round::<0>(Rounding::Up), Err(Range));
    assert_eq!(
        Decimal::new(1, 1000000)
            .to_uq64_round::<64>(Rounding::Up)?
            .0
            .raw(),
        1
    );
    assert_eq!(Decimal::NAN.to_q64_exact::<0>(), Err(NonFinite));
    Ok(())
}
