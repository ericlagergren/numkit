//! Forward derivatives in radians, including singularities and range limits.
use numkit::{ConversionError, Dpd32, Dual, d32, d64, dec};

type Result = core::result::Result<(), ConversionError>;

/// Arb at 85 decimal digits, rounded to decimal64. Derivatives use
/// k/cos²(x), ±k/√(1 − x²) and k/(1 + x²) for the seed k. Allow for
/// intermediate rounding of the scalar function and derivative factors.
#[track_caller]
fn check(actual: Dual<d64>, value: d64, slope: d64) {
    assert_eq!(actual.value, value);
    assert!(
        actual.derivative >= slope.next_down().next_down()
            && actual.derivative <= slope.next_up().next_up(),
        "expected slope near {slope}, got {}",
        actual.derivative
    );
}

#[test]
fn closed_forms() -> Result {
    let x = Dual::new(dec!(0.25 as d64), dec!(3 as d64));
    check(
        x.try_tan()?,
        dec!(0.2553419212210363 as d64),
        dec!(3.195598490198550 as d64),
    );
    check(
        x.try_asin()?,
        dec!(0.2526802551420787 as d64),
        dec!(3.098386676965934 as d64),
    );
    check(
        x.try_acos()?,
        dec!(1.318116071652818 as d64),
        dec!(-3.098386676965934 as d64),
    );
    check(
        x.try_atan()?,
        dec!(0.2449786631268642 as d64),
        dec!(2.823529411764706 as d64),
    );

    let x = Dual::new(dec!(-0.8 as d64), dec!(-2.5 as d64));
    check(
        x.try_tan()?,
        dec!(-1.029638557050364 as d64),
        dec!(-5.150388895411889 as d64),
    );
    check(
        x.try_asin()?,
        dec!(-0.9272952180016122 as d64),
        dec!(-4.166666666666667 as d64),
    );
    check(
        x.try_acos()?,
        dec!(2.498091544796509 as d64),
        dec!(4.166666666666667 as d64),
    );
    check(
        x.try_atan()?,
        dec!(-0.6747409422235527 as d64),
        dec!(-1.524390243902439 as d64),
    );
    Ok(())
}

#[test]
fn near_endpoints_and_poles() -> Result {
    let x = Dual::variable(d64::ONE.next_down());
    check(
        x.try_asin()?,
        dec!(1.570796312652761 as d64),
        dec!(70710678.11865475 as d64),
    );
    check(
        x.try_acos()?,
        dec!(1.414213562373095e-8 as d64),
        dec!(-70710678.11865475 as d64),
    );
    // Rounding the product before subtracting would lose the 1e-18
    // correction in 1 − x² = 2e-9 − 1e-18.
    let x = Dual::variable(dec!(0.999999999 as d64));
    check(
        x.try_asin()?,
        dec!(1.570751605435343 as d64),
        dec!(22360.67978058807 as d64),
    );
    let x = Dual::new(dec!(1.570796326794897 as d64), dec!(1e-25 as d64));
    // Here the scalar tangent rounds up in magnitude by almost half
    // a unit. Squaring that value puts the slope three steps above Arb.
    let t = x.try_tan()?;
    assert_eq!(t.value, dec!(-2626266436731868 as d64));
    let expected = dec!(689727.5396704300 as d64);
    assert!((t.derivative - expected).abs() <= dec!(3e-10 as d64));
    let x = Dual::new(dec!(3.141592653589793 as d64), dec!(-4 as d64));
    check(
        x.try_tan()?,
        dec!(-2.384626433832795e-16 as d64),
        x.derivative,
    );
    Ok(())
}

#[test]
fn singular_and_invalid() -> Result {
    for x in [Dpd32::ONE, -Dpd32::ONE] {
        for seed in [Dpd32::ONE, -Dpd32::ONE] {
            let z = Dual::new(x, seed);
            let inf = seed * Dpd32::INFINITY;
            assert_eq!(z.try_asin()?, Dual::new(x.try_asin()?, inf));
            assert_eq!(z.try_acos()?, Dual::new(x.try_acos()?, -inf));
        }
        assert!(Dual::constant(x).try_asin()?.derivative.is_nan());
        assert!(Dual::constant(x).try_acos()?.derivative.is_nan());
    }
    let outside = Dpd32::ONE.next_up();
    for x in [outside, -outside, Dpd32::INFINITY, Dpd32::NAN] {
        let z = Dual::variable(x);
        for y in [z.try_asin()?, z.try_acos()?] {
            assert!(y.value.is_nan() && y.derivative.is_nan());
        }
    }
    Ok(())
}

#[test]
fn range_and_signed_zero() -> Result {
    for x in [dec!(1e96 as d32), dec!(-1e96 as d32)] {
        assert!((x * x).is_infinite());
        let t = Dual::new(x, dec!(1e91 as d32)).try_atan()?;
        assert_eq!(t.value, x.try_atan()?);
        assert_eq!(t.derivative, d32::MIN_POSITIVE_SUBNORMAL);
        assert_eq!(Dual::new(x, x).try_atan()?.derivative, d32::ONE / x);
    }
    // The tangent exceeds 10^7, triggering the split product in decimal32.
    let t = Dual::new(dec!(8237491e4 as d32), dec!(1e-31 as d32)).try_tan()?;
    assert_eq!(t.value, dec!(-1189358e1 as d32));
    assert!((t.derivative - dec!(1.414573e-17 as d32)).abs() <= dec!(1e-23 as d32));

    let z = Dual::new(-d32::ZERO, -d32::ZERO);
    for t in [z.try_tan()?, z.try_asin()?, z.try_atan()?] {
        assert!(t.value.is_zero() && t.value.is_sign_negative());
        assert!(t.derivative.is_zero() && t.derivative.is_sign_negative());
    }
    assert!(!z.try_acos()?.derivative.is_sign_negative());
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn decimal_uses_default_working_precision() -> core::result::Result<(), Box<dyn std::error::Error>>
{
    use numkit::Decimal;
    let tiny = Dual::variable("1e-1000000000000".parse::<Decimal>()?);
    for t in [tiny.try_tan()?, tiny.try_asin()?, tiny.try_atan()?] {
        assert_eq!(t.derivative, Decimal::ONE);
    }
    assert_eq!(tiny.try_acos()?.derivative, -Decimal::ONE);
    let big = Dual::new(
        "1e1000000000000".parse::<Decimal>()?,
        "1e1000000000000".parse()?,
    );
    assert_eq!(big.try_atan()?.derivative, tiny.value);
    Ok(())
}
