//! Polar forms, integer powers and principal powers around the cut.
#![cfg(test)]
use numkit::{Complex, ConversionError, DecimalArithmetic, DecimalFloat, Dpd64, d32, d64, dec};
type Test = Result<(), ConversionError>;

fn close<T: DecimalFloat + core::fmt::Debug>(x: T, y: T) {
    let (mut lo, mut hi) = (y.next_down(), y.next_up());
    for _ in 1..12 {
        lo = lo.next_down();
        hi = hi.next_up();
    }
    assert!(lo <= x && x <= hi, "expected {y:?} got {x:?}");
}

#[test]
fn polar_coordinates_and_invalid_input() -> Test {
    let z = Complex::new(dec!(3 as d64), dec!(4 as d64));
    let (r, theta) = z.try_to_polar()?;
    assert_eq!(r, dec!(5 as d64));
    let w = Complex::try_from_polar(&r, &theta)?;
    close(w.re, z.re);
    close(w.im, z.im);
    let zero = Complex::try_from_polar(&d64::ONE, &-d64::ZERO)?;
    assert!(zero.im.is_sign_negative() && zero.im.is_zero());
    assert_eq!(
        Complex::try_from_polar(&-r, &theta),
        Err(ConversionError::Invalid)
    );
    assert_eq!(
        Complex::try_from_polar(&r, &d64::INFINITY),
        Err(ConversionError::NonFinite)
    );
    assert_eq!(
        Complex::new(d32::MAX, d32::MAX).try_to_polar(),
        Err(ConversionError::Range)
    );
    Ok(())
}

#[test]
fn signed_integer_and_zero_exponents() -> Test {
    let one = Complex::new(d64::ONE, d64::ZERO);
    let i = Complex::new(d64::ZERO, d64::ONE);
    assert_eq!(i.try_powi(i32::MIN)?, one);
    assert_eq!(i.try_powi(i32::MAX)?, i.conj());
    let z = Complex::new(d64::ONE, d64::ONE);
    assert_eq!(z.try_powi(2)?, Complex::new(d64::ZERO, dec!(2 as d64)));
    assert_eq!(
        z.try_powf(&dec!(-2 as d64))?,
        Complex::new(d64::ZERO, dec!(-0.5 as d64))
    );
    for n in -16..=16 {
        assert_eq!(z.try_powi(n)? * z.try_powi(-n)?, one);
    }
    let zero = Complex::new(-d64::ZERO, d64::ZERO);
    assert_eq!(zero.try_powc(&i), Err(ConversionError::Invalid));
    assert_eq!(zero.try_powf(&-d64::ZERO), Err(ConversionError::Invalid));
    assert_eq!(zero.try_powi(-1), Err(ConversionError::DivisionByZero));
    assert_eq!(zero.try_powf(&dec!(0.25 as d64))?, zero);
    assert_eq!(z.try_powf(&d64::NAN), Err(ConversionError::NonFinite));
    assert_eq!(
        Complex::new(d32::MAX, d32::ZERO).try_powi(2),
        Err(ConversionError::Range)
    );
    Ok(())
}

#[test]
fn negative_axis_and_half_turn_reduction() -> Test {
    for zero in [Dpd64::ZERO, -Dpd64::ZERO] {
        let z = Complex::new(dec!(-4 as Dpd64), zero);
        let half = z.try_powf(&dec!(0.5 as Dpd64))?;
        assert_eq!(half, z.try_sqrt()?);
        assert_eq!(half.im.is_sign_negative(), zero.is_sign_negative());
        let cube = z.try_powf(&dec!(1.5 as Dpd64))?;
        assert!(cube.re.is_zero());
        assert_eq!(cube.im.try_abs()?, dec!(8 as Dpd64));
        assert_ne!(cube.im.is_sign_negative(), zero.is_sign_negative());
        let i = Complex::new(Dpd64::ZERO, Dpd64::ONE);
        let w = Complex::new(-Dpd64::ONE, zero).try_powc(&i)?;
        let expected = if zero.is_sign_negative() {
            dec!(23.14069263277927 as Dpd64)
        } else {
            dec!(0.04321391826377225 as Dpd64)
        };
        close(w.re, expected);
        assert!(w.im.is_zero());
    }
    Ok(())
}

#[test]
fn mpmath_reference_components() -> Test {
    // mp.dps=130, mp.power(mp.mpc(x,y),mp.mpc(a,b)), from exact decimal strings.
    for (x, y, a, b, re, im) in [
        (
            "0.75",
            "-1.125",
            "0.35",
            "0.875",
            "2.61774676916626551086027",
            "-0.209967910943004488204821",
        ),
        (
            "-2.125",
            "1.25",
            "-0.4",
            "-1.5",
            "-25.7106823121090954705691",
            "-23.6712767923802750629436",
        ),
        (
            "2",
            "3",
            "0.35",
            "0",
            "1.47476836692426957303895",
            "0.528289685168864682820299",
        ),
    ] {
        let v = |s: &str| s.parse::<d64>().unwrap();
        let z = Complex::new(v(x), v(y));
        let p = Complex::new(v(a), v(b));
        let r = z.try_powc(&p)?;
        close(r.re, v(re));
        close(r.im, v(im));
        if p.im.is_zero() {
            assert_eq!(r, z.try_powf(&p.re)?);
        }
        assert_eq!(z.conj().try_powc(&p.conj())?, r.conj());
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn decimal_iterates_bound_their_precision() -> Test {
    use numkit::Decimal;
    let x = Decimal::new(1000001, 6);
    let z = Complex::new(x, Decimal::ZERO).try_powi(1_000_000)?;
    assert!(z.re > Decimal::from(2) && z.re < Decimal::from(3));
    assert!(z.re.precision() <= 34);
    assert!(z.im.is_zero());
    Ok(())
}

#[test]
fn full_width_imaginary_axis_exponents() -> Test {
    let i = Complex::new(d64::ZERO, d64::ONE);
    let one = Complex::new(d64::ONE, d64::ZERO);
    for (p, expected) in [
        (dec!(9999999999999999 as d64), i.conj()),
        (dec!(-9999999999999999 as d64), i),
        (dec!(9999999999999997 as d64), i),
        (
            dec!(9999999999999998 as d64),
            Complex::new(-d64::ONE, d64::ZERO),
        ),
        (dec!(9999999999999996 as d64), one),
        (dec!(-9999999999999996 as d64), one),
        (
            dec!(9999999999999999e1 as d64),
            Complex::new(-d64::ONE, d64::ZERO),
        ),
        (dec!(9999999999999999e2 as d64), one),
    ] {
        assert_eq!(i.try_powf(&p)?, expected, "i^{p}");
        assert_eq!(i.conj().try_powf(&p)?, expected.conj(), "(-i)^{p}");
    }
    let small = Complex::new(d32::ZERO, d32::ONE);
    for p in [dec!(999999.9 as d32), dec!(3.999999 as d32)] {
        let residual = p.try_sub(&p.try_ceil()?)?;
        assert_eq!(small.try_powf(&p)?, small.try_powf(&residual)?);
        assert_eq!(small.try_powf(&-p)?, small.try_powf(&p)?.conj());
    }
    Ok(())
}
