//! Complex tangent and direct hyperbolic functions, including range limits.

use numkit::{Complex, ConversionError, DecimalFloat, Dpd32, Dpd128, d32, d64, dec};

type Result = core::result::Result<(), ConversionError>;

// References computed with mpmath at 140 digits using mp.mpc on decimal
// strings, then mp.tan, mp.sinh, mp.cosh or mp.tanh. Allow a few steps
// around the nearest decimal for rounding in the intermediate operations.
#[track_caller]
fn check<T: DecimalFloat + core::fmt::Debug>(actual: Complex<T>, re: T, im: T) {
    for (v, expected) in [(actual.re, re), (actual.im, im)] {
        let mut lo = expected.next_down();
        let mut hi = expected.next_up();
        for _ in 1..4 {
            lo = lo.next_down();
            hi = hi.next_up();
        }
        assert!(v >= lo && v <= hi, "expected {expected:?}, got {v:?}");
    }
}

#[test]
fn complex_references() -> Result {
    let z = Complex::new(dec!(0.75 as d64), dec!(-1.125 as d64));
    check(
        z.try_tan()?,
        dec!(0.2049378540077493 as d64),
        dec!(-0.9638123281932743 as d64),
    );
    check(
        z.try_sinh()?,
        dec!(0.3545636641813537 as d64),
        dec!(-1.168150772385691 as d64),
    );
    check(
        z.try_cosh()?,
        dec!(0.5582370290444178 as d64),
        dec!(-0.7419497393111719 as d64),
    );
    check(
        z.try_tanh()?,
        dec!(1.234911847526284 as d64),
        dec!(-0.4512567886664544 as d64),
    );

    let z = Complex::new(dec!(-2 as d64), dec!(0.25 as d64));
    check(
        z.try_tan()?,
        dec!(1.596689210770756 as d64),
        dec!(1.099398135211779 as d64),
    );
    check(
        z.try_sinh()?,
        dec!(-3.514110100973512 as d64),
        dec!(0.9307821094643965 as d64),
    );
    check(
        z.try_cosh()?,
        dec!(3.645238137997194 as d64),
        dec!(-0.8972996245648262 as d64),
    );
    check(
        z.try_tanh()?,
        dec!(-0.9682145721835091 as d64),
        dec!(0.0170094613846015 as d64),
    );
    Ok(())
}

#[test]
fn dpd128_references() -> core::result::Result<(), Box<dyn std::error::Error>> {
    let z = Complex::new("1.25".parse::<Dpd128>()?, "2.25".parse()?);
    check(
        z.try_tan()?,
        "0.01353611973302664618412640353881177".parse()?,
        "1.017868840348699928936716005212483".parse()?,
    );
    check(
        z.try_sinh()?,
        "-1.006283311981248027161474240518474".parse()?,
        "1.469332003182154595368058086394049".parse()?,
    );
    check(
        z.try_cosh()?,
        "-1.186258068152356085943150298669974".parse()?,
        "1.246410299965422023942417022866378".parse()?,
    );
    check(
        z.try_tanh()?,
        "1.021736205045112605661511842949197".parse()?,
        "-0.1650816787879521090902036703665066".parse()?,
    );
    Ok(())
}

#[test]
fn other_interchange_widths() -> core::result::Result<(), Box<dyn std::error::Error>> {
    use numkit::{Bid96, Dpd256};
    let z = Complex::new(Bid96::ONE, Bid96::ONE);
    check(
        z.try_sinh()?,
        "0.6349639147847361082550822".parse()?,
        "1.298457581415977294826042".parse()?,
    );
    check(
        z.try_cosh()?,
        "0.8337300251311490488838854".parse()?,
        "0.9888977057628650963821295".parse()?,
    );
    let z = Complex::new(Dpd256::ONE, Dpd256::ONE);
    let re = "0.2717525853195117165288437224985889207094641114617794530980846270754671".parse()?;
    let im = "1.083923327338694543475752061211971721344967527475389856319722042538956".parse()?;
    check(z.try_tan()?, re, im);
    check(z.try_tanh()?, im, re);
    Ok(())
}

#[cfg(not(feature = "alloc"))]
#[test]
fn propagate_angle_reduction_limit() -> Result {
    use numkit::Bid256;
    let x = Bid256::parse_exact("1e32841")?;
    let z = Complex::new(Bid256::ONE, x);
    let range = Err(ConversionError::Range);
    assert_eq!(z.try_sinh(), range);
    assert_eq!(z.try_cosh(), range);
    assert_eq!(z.try_tanh(), range);
    assert_eq!(Complex::new(x, Bid256::ONE).try_tan(), range);
    Ok(())
}

#[test]
fn near_poles() -> Result {
    // Both cos(2x) and cosh(2y) round to ±1. Exercise both orders of
    // |cos(x)| and |sinh(y)|, and a subnormal input magnified by the pole.
    let x = dec!(1.570796326794897 as d64);
    for (y, re, im) in [
        (
            dec!(1e-16 as d64),
            dec!(-2456813260193568 as d64),
            dec!(645224620656416.4 as d64),
        ),
        (
            dec!(-1e-15 as d64),
            dec!(-332553482664143.1 as d64),
            dec!(-873374049939132 as d64),
        ),
        (
            d64::MIN_POSITIVE_SUBNORMAL,
            dec!(-2626266436731868 as d64),
            dec!(6.897275396704300e-368 as d64),
        ),
    ] {
        check(Complex::new(x, y).try_tan()?, re, im);
        check(Complex::new(y, x).try_tanh()?, im, re);
    }
    assert_eq!(Complex::new(x, -d64::ZERO).try_tan()?.re, x.try_tan()?);
    Ok(())
}

#[test]
fn decaying_components() -> Result {
    let x = dec!(2 as d32);
    // Squaring sinh(116) would overflow. The true real part of tan is
    // -2.652728... minimum subnormals. At 117 it rounds to negative zero.
    let t = Complex::new(x, dec!(116 as d32)).try_tan()?;
    assert_eq!(t, Complex::new(dec!(-3e-101 as d32), d32::ONE));
    for y in [dec!(117 as d32), dec!(250 as d32), d32::MAX, d32::INFINITY] {
        let t = Complex::new(x, -y).try_tan()?;
        assert_eq!(t.im, -d32::ONE);
        assert!(t.re.is_zero() && t.re.is_sign_negative());
        let u = Complex::new(y, -x).try_tanh()?;
        assert_eq!(u.re, d32::ONE);
        assert!(u.im.is_zero() && !u.im.is_sign_negative());
    }
    check(
        Complex::new(dec!(2 as d64), dec!(400 as d64)).try_tan()?,
        dec!(-5.551713275564407e-348 as d64),
        d64::ONE,
    );
    Ok(())
}

#[test]
fn overflow_in_only_one_or_neither_component() -> Result {
    // The scalar functions overflow. Dividing this real part by three
    // also rounds, so the last exponential must retain the remainder.
    let z = Complex::new(dec!(-224.1011 as d32), dec!(0.7853982 as d32));
    assert!(z.re.try_sinh()?.is_infinite() && z.re.try_cosh()?.is_infinite());
    let re = dec!(7.487315e96 as d32);
    let im = dec!(7.487316e96 as d32);
    check(z.try_sinh()?, -re, im);
    check(z.try_cosh()?, re, -im);

    // Even exp(|x|/2) overflows, but the imaginary components fit.
    let z = Complex::new(dec!(-451 as d32), -d32::MIN_POSITIVE_SUBNORMAL);
    let s = z.try_sinh()?;
    let c = z.try_cosh()?;
    assert_eq!(s.re, d32::NEG_INFINITY);
    assert_eq!(c.re, d32::INFINITY);
    let mag = dec!(3.679437e94 as d32);
    check(Complex::new(s.im, c.im), -mag, mag);
    Ok(())
}

#[test]
fn axes_and_zero_signs() -> Result {
    for x in [Dpd32::ZERO, -Dpd32::ZERO] {
        for y in [Dpd32::ZERO, -Dpd32::ZERO] {
            let z = Complex::new(x, y);
            for w in [z.try_tan()?, z.try_sinh()?, z.try_tanh()?] {
                assert_eq!(w, z);
                assert_eq!(w.re.is_sign_negative(), x.is_sign_negative());
                assert_eq!(w.im.is_sign_negative(), y.is_sign_negative());
            }
            let w = z.try_cosh()?;
            assert_eq!(w, Complex::new(Dpd32::ONE, Dpd32::ZERO));
            assert_eq!(
                w.im.is_sign_negative(),
                x.is_sign_negative() ^ y.is_sign_negative()
            );
        }
    }
    let z = Complex::new(-Dpd32::ZERO, Dpd32::ONE);
    let t = z.try_tan()?;
    assert!(t.re.is_zero() && t.re.is_sign_negative());
    assert_eq!(t.im, Dpd32::ONE.try_tanh()?);
    let z = Complex::new(-Dpd32::ONE, -Dpd32::ZERO);
    let t = z.try_tanh()?;
    assert!(t.im.is_zero() && t.im.is_sign_negative());
    assert_eq!(t.re, -Dpd32::ONE.try_tanh()?);
    Ok(())
}

#[test]
fn nonfinite_arguments() -> Result {
    for angle in [d32::INFINITY, d32::NAN] {
        let z = Complex::new(d32::ONE, angle);
        for w in [
            z.try_sinh()?,
            z.try_cosh()?,
            z.try_tanh()?,
            Complex::new(angle, d32::ONE).try_tan()?,
        ] {
            assert!(w.re.is_nan() && w.im.is_nan());
        }
    }
    let z = Complex::new(d32::ONE, d32::NAN).try_tan()?;
    assert!(z.re.is_nan() && z.im.is_nan());
    let z = Complex::new(d32::NEG_INFINITY, -d32::ZERO);
    let s = z.try_sinh()?;
    assert_eq!(s.re, d32::NEG_INFINITY);
    assert!(s.im.is_zero() && s.im.is_sign_negative());
    let c = z.try_cosh()?;
    assert_eq!(c.re, d32::INFINITY);
    assert!(c.im.is_zero() && !c.im.is_sign_negative());
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn decimal_working_precision_and_exponent_gaps()
-> core::result::Result<(), Box<dyn std::error::Error>> {
    use numkit::Decimal;
    let z = Complex::new(Decimal::ONE, Decimal::ONE);
    check(
        z.try_tan()?,
        "0.2717525853195117".parse()?,
        "1.083923327338695".parse()?,
    );
    check(
        z.try_sinh()?,
        "0.6349639147847361".parse()?,
        "1.298457581415977".parse()?,
    );
    check(
        z.try_cosh()?,
        "0.833730025131149".parse()?,
        "0.9888977057628651".parse()?,
    );
    check(
        z.try_tanh()?,
        "1.083923327338695".parse()?,
        "0.2717525853195117".parse()?,
    );
    let z = Complex::new(Decimal::ONE, "1e-1000000000000".parse()?);
    check(
        z.try_tan()?,
        "1.557407724654902".parse()?,
        "3.425518820814760e-1000000000000".parse()?,
    );
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn overflowing_third_argument() -> core::result::Result<(), Box<dyn std::error::Error>> {
    use numkit::{Decimal, MAX_EXPONENT};

    // Both sine and cosine are positive at one radian.
    let x = Decimal::from_parts(false, 1u8.into(), MAX_EXPONENT + 2)?;
    for re in [x.clone(), -x] {
        let z = Complex::new(re, Decimal::ONE);
        let signed = Decimal::INFINITY.with_sign(z.re.is_sign_negative());
        let s = z.try_sinh()?;
        let c = z.try_cosh()?;
        assert_eq!(s.re, signed);
        assert_eq!(s.im, Decimal::INFINITY);
        assert_eq!(c.re, Decimal::INFINITY);
        assert_eq!(c.im, signed);
    }
    Ok(())
}
