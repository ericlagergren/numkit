//! Hyperbolic chain rules and derivative behavior near scalar range limits.
use numkit::{ConversionError, Dpd32, Dual, d32, d64, dec};

type Result = core::result::Result<(), ConversionError>;

/// Values and closed-form derivatives evaluated at 100 decimal digits in
/// mpmath. Allow two adjacent steps for rounding the derivative in stages.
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
    let x = Dual::new(dec!(-0.8 as d64), dec!(-2.5 as d64));
    check(
        x.try_sinh()?,
        dec!(-0.888105982187623 as d64),
        dec!(-3.343587365762111 as d64),
    );
    check(
        x.try_cosh()?,
        dec!(1.337434946304845 as d64),
        dec!(2.220264955469058 as d64),
    );
    check(
        x.try_tanh()?,
        dec!(-0.664036770267849 as d64),
        dec!(-1.39763791933061 as d64),
    );
    check(
        x.try_asinh()?,
        dec!(-0.7326682560454109 as d64),
        dec!(-1.952172023607576 as d64),
    );
    check(
        x.try_atanh()?,
        dec!(-1.09861228866811 as d64),
        dec!(-6.944444444444444 as d64),
    );
    let positive = Dual::new(dec!(1.25 as d64), dec!(3 as d64));
    check(
        positive.try_acosh()?,
        dec!(0.6931471805599453 as d64),
        dec!(4 as d64),
    );
    Ok(())
}

#[test]
fn near_one() -> Result {
    // Rounding x² first would discard the 1e−18 correction.
    check(
        Dual::variable(dec!(1.000000001 as d64)).try_acosh()?,
        dec!(4.472135954626901e-5 as d64),
        dec!(22360.67976940773 as d64),
    );
    check(
        Dual::variable(dec!(0.999999999 as d64)).try_atanh()?,
        dec!(10.70820650850318 as d64),
        dec!(500000000.25 as d64),
    );
    Ok(())
}

#[test]
fn endpoints_and_invalid_domains() -> Result {
    let one = Dpd32::ONE;
    for seed in [one, -one, Dpd32::ZERO] {
        let positive = Dual::new(one, seed);
        let negative = Dual::new(-one, seed);
        let a = positive.try_acosh()?;
        let b = positive.try_atanh()?;
        let c = negative.try_atanh()?;
        assert_eq!(a.value, Dpd32::ZERO);
        assert_eq!(b.value, Dpd32::INFINITY);
        assert_eq!(c.value, -Dpd32::INFINITY);
        for slope in [a.derivative, b.derivative, c.derivative] {
            if seed.is_zero() {
                assert!(slope.is_nan());
            } else {
                assert_eq!(slope, seed * Dpd32::INFINITY);
            }
        }
    }
    for x in [one.next_down(), -Dpd32::INFINITY, Dpd32::NAN] {
        let y = Dual::variable(x).try_acosh()?;
        assert!(y.value.is_nan() && y.derivative.is_nan());
    }
    for x in [one.next_up(), -one.next_up(), Dpd32::INFINITY, Dpd32::NAN] {
        let y = Dual::variable(x).try_atanh()?;
        assert!(y.value.is_nan() && y.derivative.is_nan());
    }
    Ok(())
}

#[test]
fn finite_slopes_at_overflow() -> Result {
    // The tangent rounds to one and cosh² overflows, yet the slope is normal.
    let x = Dual::new(dec!(120 as d32), dec!(1e20 as d32));
    let y = x.try_tanh()?;
    assert_eq!(y.value, d32::ONE);
    assert!((y.derivative - dec!(2.351713e-84 as d32)).abs() <= dec!(2e-90 as d32));
    // Even cosh overflows here. A large seed recovers a subnormal slope.
    let x = Dual::new(dec!(-225 as d32), dec!(-1e96 as d32));
    assert_eq!(x.try_tanh()?.derivative, dec!(-1.48e-99 as d32));

    // exp(|x|/2) also overflows here. The quarter needs rounding.
    let x = Dual::new(dec!(-450.1235 as d32), d32::MIN_POSITIVE_SUBNORMAL);
    let s = x.try_sinh()?;
    let c = x.try_cosh()?;
    assert_eq!(s.value, -d32::INFINITY);
    assert_eq!(c.value, d32::INFINITY);
    assert!((s.derivative - dec!(1.531518e94 as d32)).abs() <= dec!(4e88 as d32));
    assert_eq!(c.derivative, -s.derivative);
    let zero = Dual::constant(x.value).try_cosh()?.derivative;
    assert!(zero.is_zero() && zero.is_sign_negative());

    let big = dec!(1e96 as d32);
    assert_eq!(Dual::new(-big, big).try_asinh()?.derivative, d32::ONE);
    assert_eq!(Dual::new(big, big).try_acosh()?.derivative, d32::ONE);
    Ok(())
}

#[test]
fn signed_zero() -> Result {
    let x = Dual::new(-d32::ZERO, -d32::ZERO);
    for y in [x.try_sinh()?, x.try_tanh()?, x.try_asinh()?, x.try_atanh()?] {
        assert!(y.value.is_zero() && y.value.is_sign_negative());
        assert!(y.derivative.is_zero() && y.derivative.is_sign_negative());
    }
    let c = x.try_cosh()?;
    assert_eq!(c.value, d32::ONE);
    assert!(c.derivative.is_zero() && !c.derivative.is_sign_negative());
    Ok(())
}

#[test]
fn infinities_and_nans() -> Result {
    let inf = Dpd32::INFINITY;
    let x = Dual::new(-inf, -Dpd32::ONE);
    assert_eq!(x.try_sinh()?, Dual::new(-inf, -inf));
    assert_eq!(x.try_cosh()?, Dual::new(inf, inf));
    for slope in [x.try_tanh()?.derivative, x.try_asinh()?.derivative] {
        assert!(slope.is_zero() && slope.is_sign_negative());
    }
    assert_eq!(Dual::new(Dpd32::MAX, -inf).try_tanh()?.derivative, -inf);
    assert!(Dual::new(inf, inf).try_tanh()?.derivative.is_nan());
    let nan = Dual::variable(Dpd32::NAN);
    for y in [
        nan.try_sinh()?,
        nan.try_cosh()?,
        nan.try_tanh()?,
        nan.try_asinh()?,
    ] {
        assert!(y.value.is_nan() && y.derivative.is_nan());
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn decimal_extremes() -> core::result::Result<(), Box<dyn std::error::Error>> {
    use numkit::Decimal;
    let tiny = Dual::variable("1e-1000000000000".parse::<Decimal>()?);
    assert_eq!(tiny.try_cosh()?.derivative, tiny.value);
    for y in [
        tiny.try_sinh()?,
        tiny.try_tanh()?,
        tiny.try_asinh()?,
        tiny.try_atanh()?,
    ] {
        assert_eq!(y.derivative, Decimal::ONE);
    }
    let huge = "1e1000000000000".parse::<Decimal>()?;
    let big = Dual::new(huge.clone(), huge);
    assert_eq!(big.try_asinh()?.derivative, Decimal::ONE);
    assert_eq!(big.try_acosh()?.derivative, Decimal::ONE);
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn overflowing_quarter_argument() -> core::result::Result<(), Box<dyn std::error::Error>> {
    use numkit::{Decimal, MAX_EXPONENT};

    // This is a finite Decimal, but even |x| / 4 overflows the working context.
    let x = Decimal::from_parts(false, 1u8.into(), MAX_EXPONENT + 2)?;
    for value in [x.clone(), -x] {
        let small = Dual::new(value.clone(), Decimal::new(5, 1));
        assert_eq!(small.try_sinh()?.derivative, Decimal::INFINITY);
        let cosh = small.try_cosh()?.derivative;
        assert!(cosh.is_infinite());
        assert_eq!(cosh.is_sign_negative(), value.is_sign_negative());

        let large = Dual::new(value, Decimal::from(-2));
        let tanh = large.try_tanh()?.derivative;
        assert!(tanh.is_zero() && tanh.is_sign_negative());
    }
    Ok(())
}
