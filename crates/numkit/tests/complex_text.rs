//! Cartesian text keeps signs, fractional slashes and exponent markers local.
use numkit::{Bid32, Complex, ComplexParseError, Dpd128, Fixed64, Rational64};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn decimal_parts() -> Test {
    let z = " \t( 1.25,-0.00 ) ".parse::<Complex<Bid32>>()?;
    assert_eq!(z.to_string(), "(1.25, -0.00)");
    for input in [
        "(1e+100,-1e-90)",
        "(-0.000,0E+12)",
        "(-sNaN32, NaN8)",
        "(Infinity, -Infinity)",
        "(-1.200, 6.2200)",
    ] {
        let z = input.parse::<Complex<Dpd128>>()?;
        let copy = z.to_string().parse::<Complex<Dpd128>>()?;
        assert_eq!(copy.re.to_bits(), z.re.to_bits());
        assert_eq!(copy.im.to_bits(), z.im.to_bits());
    }
    Ok(())
}

#[test]
fn integers_and_fractions() -> Test {
    let z = Complex::new(Fixed64::<2>::MIN, Fixed64::<2>::MAX);
    assert_eq!(z.to_string().parse::<Complex<Fixed64<2>>>()?, z);
    let pair = "(-1/3,2/5)".parse::<Complex<Rational64>>()?;
    assert_eq!(pair.to_string(), "(-1/3, 2/5)");
    assert_eq!(pair.to_string().parse::<Complex<Rational64>>()?, pair);
    Ok(())
}

#[test]
fn syntax_and_component_errors() {
    type C = Complex<Bid32>;
    for input in [
        "",
        "1,2",
        "(1)",
        "(1,)",
        "( ,2)",
        "(1,2,3)",
        "(1,2)junk",
        "1+2i",
    ] {
        assert!(matches!(input.parse::<C>(), Err(ComplexParseError::Syntax)));
    }
    assert!(matches!(
        "(x, 1)".parse::<C>(),
        Err(ComplexParseError::Real(_))
    ));
    assert!(matches!(
        "(1, x)".parse::<C>(),
        Err(ComplexParseError::Imaginary(_))
    ));
}

#[cfg(feature = "alloc")]
#[test]
fn promoted_fractions() -> Test {
    use numkit::Rational;
    let x="(1/3, -12345678901234567890123456789012345678901234567890123456789012345678901234567890123456/11)".parse::<Complex<Rational>>()?;
    assert_eq!(x.to_string().parse::<Complex<Rational>>()?, x);
    Ok(())
}
