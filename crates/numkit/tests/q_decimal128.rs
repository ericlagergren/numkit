//! Binary/decimal conversion at the 128-bit word and precision boundaries.

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64,
    ConversionError::{self, Inexact, NonFinite, Range},
    DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128,
    Fixed256, Numeric, Rational256, Rounding,
    Rounding::{
        Ceiling, Down, Floor, HalfCeiling, HalfDown, HalfEven, HalfFloor, HalfUp, Up, ZeroFiveUp,
    },
    Scaled96, Scaled128, Scaled256, Status,
    binary_fixed::{FractionalBits128, Q128, UQ128},
};
type Test = Result<(), Box<dyn std::error::Error>>;
const MODES: [Rounding; 10] = [
    Ceiling,
    Down,
    Floor,
    HalfCeiling,
    HalfDown,
    HalfEven,
    HalfFloor,
    HalfUp,
    Up,
    ZeroFiveUp,
];

#[test]
fn const_and_all_bounded_formats() -> Test {
    const TO: Result<Q128<128>, ConversionError> = Fixed32::<1>::from_raw(-5).to_q128_exact();
    const FROM: Result<(Fixed32<1>, Status), ConversionError> =
        Fixed32::from_q128_round(Q128::<128>::MIN, HalfEven);
    assert_eq!(TO?, Q128::MIN);
    assert_eq!(FROM?.0.raw(), -5);
    macro_rules! formats {
        ($($t:ty),+) => {$(
            let x = <$t>::parse_exact("0.5")?;
            let s = Q128::<127>::from_raw(1<<126);
            let u = UQ128::<128>::from_raw(1<<127);
            assert_eq!(x.to_q128_exact::<127>()?,s);
            assert_eq!(x.to_uq128_exact::<128>()?,u);
            assert_eq!(<$t>::from_q128_round(s,HalfEven)?.0,x);
            assert_eq!(<$t>::from_uq128_round(u,HalfEven)?.0,x);
        )+};
    }
    formats!(Bid32,Bid64,Bid96,Bid128,Bid256,Dpd32,Dpd64,Dpd96,Dpd128,Dpd256,
        Fixed32<1>,Fixed64<1>,Fixed96<1>,Fixed128<1>,Fixed256<1>,Numeric<12,1>,
        Compact64,Scaled96,Scaled128,Scaled256,DotNetDecimal);
    Ok(())
}

#[test]
fn decimal_word_boundaries() -> Test {
    let top = Bid256::parse_exact("340282366920938463463374607431768211455.5")?;
    assert_eq!(top.to_uq128_round::<0>(Floor)?.0, UQ128::MAX);
    assert_eq!(top.to_uq128_exact::<0>(), Err(Range));
    let signed = Dpd256::parse_exact("-170141183460469231731687303715884105728.5")?;
    assert_eq!(signed.to_q128_round::<0>(HalfEven)?.0, Q128::MIN);
    assert_eq!(signed.to_q128_exact::<0>(), Err(Inexact));
    assert_eq!(signed.to_q128_round::<0>(Floor), Err(Range));
    assert_eq!(Bid32::NAN.to_q128_exact::<128>(), Err(NonFinite));
    assert_eq!(Dpd128::INFINITY.to_uq128_exact::<0>(), Err(NonFinite));
    assert_eq!(Bid256::MAX.to_q128_round::<0>(Down), Err(Range));
    let tiny = -Bid256::MIN_POSITIVE_SUBNORMAL;
    assert_eq!(tiny.to_q128_round::<128>(Floor)?.0.raw(), -1);
    assert_eq!(tiny.to_uq128_round::<128>(Ceiling)?.0, UQ128::ZERO);
    assert_eq!(tiny.to_uq128_round::<128>(Floor), Err(Range));
    assert_eq!((-Bid64::ZERO).to_uq128_exact::<128>()?, UQ128::ZERO);
    assert_eq!(
        Fixed64::<0>::from_uq128_round(UQ128::<0>::MAX, Down),
        Err(Range)
    );
    Ok(())
}

fn compare<const F: u8>() -> Test
where
    (): FractionalBits128<F>,
{
    for n in [
        i128::MIN,
        i128::MIN + 1,
        -65537,
        -15000,
        -5000,
        -1,
        0,
        1,
        250,
        5000,
        15000,
        32767,
        i128::MAX,
    ] {
        let a = Fixed128::<4>::from_raw(n);
        let fraction = Rational256::new(Fixed256::from_i128(n), [10000, 0, 0, 0])?;
        let x = Q128::<F>::from_raw(n);
        let y = UQ128::<F>::from_raw(n as u128);
        let rx = Rational256::from(x);
        let ry = Rational256::from(y);
        for mode in MODES {
            assert_eq!(
                a.to_q128_round::<F>(mode),
                Q128::<F>::from_rational_round(fraction, mode)
            );
            assert_eq!(
                a.to_uq128_round::<F>(mode),
                UQ128::<F>::from_rational_round(fraction, mode)
            );
            let actual = Fixed256::<33>::from_q128_round(x, mode);
            let expected = Fixed256::<33>::from_rational_round(rx, mode);
            assert_eq!(
                actual.map(|(v, s)| (v, s.contains(Status::INEXACT))),
                expected.map(|(v, s)| (v, s.contains(Status::INEXACT)))
            );
            assert_eq!(
                Bid256::from_uq128_round(y, mode)?.0,
                Bid256::from_rational_round(ry, mode)?.0
            );
            assert_eq!(
                Dpd64::from_q128_round(x, mode)?.0,
                Dpd64::from_rational_round(rx, mode)?.0
            );
        }
        #[cfg(all(feature = "apd", feature = "apr"))]
        {
            use numkit::{Decimal, Rational};
            let dx = Decimal::from(x);
            let dy = Decimal::from(y);
            assert_eq!(dx.to_q128_exact::<F>()?, x);
            assert_eq!(dy.to_uq128_exact::<F>()?, y);
            assert_eq!(dx.to_rational()?, Rational::from(rx));
            assert_eq!(dy.to_rational()?, Rational::from(ry));
        }
    }
    Ok(())
}

#[test]
fn rational_conversion_checks() -> Test {
    compare::<0>()?;
    compare::<1>()?;
    compare::<63>()?;
    compare::<64>()?;
    compare::<65>()?;
    compare::<96>()?;
    compare::<127>()?;
    compare::<128>()
}

#[cfg(feature = "apd")]
#[test]
fn promoted_ties_and_rounding_carries() -> Test {
    use numkit::{Context, Decimal as D, MAX_EXPONENT};
    type U = UQ128<128>;
    let mut cx = Context::UNLIMITED;
    let delta = D::new(1, 10_000);
    // 2^-129 and 1 - 2^-129 are the first and last half-grid points.
    let half =
        D::ONE.checked_div_exact(&"680564733841876926926749214863536422912".parse::<D>()?)?;
    let below = cx.sub(&half, &delta);
    let above = cx.add(&half, &delta);
    assert_eq!(half.to_q128_round::<128>(HalfEven)?.0.raw(), 0);
    assert_eq!(below.to_q128_round::<128>(HalfUp)?.0.raw(), 0);
    assert_eq!(above.to_q128_round::<128>(HalfEven)?.0.raw(), 1);
    assert_eq!((-&above).to_q128_round::<128>(HalfEven)?.0.raw(), -1);
    assert_eq!((-&below).to_uq128_round::<128>(HalfFloor)?.0, U::ZERO);
    assert_eq!((-&above).to_uq128_round::<128>(HalfFloor), Err(Range));

    let top = cx.sub(&D::ONE, &half);
    assert_eq!(top.to_uq128_round::<128>(HalfEven), Err(Range));
    assert_eq!(top.to_uq128_round::<128>(HalfDown)?.0, U::MAX);
    assert_eq!(
        cx.sub(&top, &delta).to_uq128_round::<128>(HalfEven)?.0,
        U::MAX
    );
    assert_eq!(
        cx.add(&top, &delta).to_uq128_round::<128>(HalfDown),
        Err(Range)
    );

    // A sticky tail just above an exact grid point changes the flags
    // and the upward result, even if the quotient has no remainder.
    let last = D::from(U::MAX);
    let larger = cx.add(&last, &delta);
    assert_eq!(last.to_uq128_round::<128>(Up)?, (U::MAX, Status::EMPTY));
    assert_eq!(larger.to_uq128_round::<128>(Up), Err(Range));
    assert_eq!(
        larger.to_uq128_round::<128>(Down)?,
        (U::MAX, Status::INEXACT | Status::ROUNDED)
    );

    let wide: D = format!("{}.{}1", u128::MAX, "0".repeat(4096)).parse()?;
    assert_eq!(wide.to_uq128_round::<0>(Floor)?.0, UQ128::MAX);
    assert_eq!(wide.to_uq128_round::<0>(Ceiling), Err(Range));
    let tiny: D = format!("{}e-{MAX_EXPONENT}", "9".repeat(200)).parse()?;
    assert_eq!(tiny.to_q128_round::<128>(Up)?.0.raw(), 1);
    assert_eq!(tiny.to_q128_exact::<0>(), Err(Inexact));
    let huge: D = format!("1e{MAX_EXPONENT}").parse()?;
    assert_eq!(huge.to_uq128_round::<0>(Down), Err(Range));
    assert_eq!(D::NAN.to_uq128_round::<0>(Down), Err(NonFinite));
    Ok(())
}

#[cfg(feature = "apd")]
#[test]
fn prefix_lengths_against_full_big_integers() -> Test {
    use num_bigint::BigUint;
    use numkit::Decimal as D;
    // Include both sides of the direct 115-digit path, the 129-place
    // clipping point and a much longer input. Retain all digits here.
    for digits in [114, 115, 116, 120, 128, 129, 130, 131, 512, 4096] {
        let text: String = "314159265358979323846"
            .chars()
            .cycle()
            .take(digits)
            .collect();
        let x = format!("0.{text}").parse::<D>()?;
        let n = text
            .parse::<BigUint>()
            .map_err(|_| "invalid decimal fixture")?
            << 128usize;
        let d = BigUint::from(10u8).pow(digits as u32);
        let q = u128::try_from(&n / &d).map_err(|_| "out-of-range reference")?;
        let twice = (&n % &d) << 1usize;
        assert!(twice != BigUint::ZERO && twice != d);
        for mode in MODES {
            for neg in [false, true] {
                let inc = match mode {
                    Floor => neg,
                    Ceiling => !neg,
                    Down => false,
                    Up => true,
                    ZeroFiveUp => q & 1 == 0,
                    _ => twice > d,
                };
                let raw = (q + u128::from(inc)) as i128;
                let signed = if neg { -&x } else { x.clone() };
                let (v, flags) = signed.to_q128_round::<128>(mode)?;
                assert_eq!(v.raw(), if neg { -raw } else { raw });
                assert_eq!(flags, Status::ROUNDED | Status::INEXACT);
            }
        }
    }
    Ok(())
}
