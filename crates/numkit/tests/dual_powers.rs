//! Chain rules for powers with independent base and exponent seeds.

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, ConversionError, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
    Dual, d32, d64, dec,
};

type Result = core::result::Result<(), ConversionError>;

#[test]
fn all_widths() -> Result {
    macro_rules! check {
        ($($t:ident),+) => {$({
            let one = $t::ONE;
            let two = one + one;
            let three = two + one;
            let x = Dual::new(-two, three);
            let cubic = Dual::new($t::parse_exact("-8")?, $t::parse_exact("36")?);
            assert_eq!(x.try_powi(3)?, cubic);
            assert_eq!(x.try_pow(&Dual::constant(three))?, cubic);
            assert_eq!(x.try_powi(0)?, Dual::constant(one));
            assert_eq!(x.try_powi(1)?, x);
            let reciprocal = Dual::new($t::parse_exact("0.25")?, $t::parse_exact("0.75")?);
            assert_eq!(x.try_powi(-2)?, reciprocal);
            assert_eq!(x.try_pow(&Dual::constant(-two))?, reciprocal);
            let varying = x.try_pow(&Dual::variable(three))?;
            assert_eq!(varying.value, cubic.value);
            assert!(varying.derivative.is_nan());
            let fractional = x.try_pow(&Dual::constant($t::parse_exact("0.5")?))?;
            assert!(fractional.value.is_nan() && fractional.derivative.is_nan());
        })+};
    }
    check!(
        Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
    );
    Ok(())
}

#[test]
fn analytic_slopes() -> Result {
    // x^y and x^y (y dx/x + dy ln x) evaluated with mpmath at 110 digits.
    // Allow for scalar rounding of each step in the derivative.
    for (x, dx, y, dy, value, slope) in [
        ("2", "1", "2", "1", "4", "6.772588722239781"),
        (
            "1.75",
            "-2.25",
            "-0.875",
            "1.5",
            "0.6128323849532952",
            "1.203862450039431",
        ),
        (
            "0.125",
            "3",
            "1.75",
            "-0.125",
            "0.02627801297667858",
            "1.110506993997564",
        ),
        (
            "1.000000001",
            "0",
            "2.25",
            "1",
            "1.00000000225",
            "1.00000000175e-9",
        ),
        ("9", "-2.5", "0.5", "2", "3", "12.76668079735065"),
    ] {
        let real = d64::parse_exact;
        let base = Dual::new(real(x)?, real(dx)?);
        let exponent = Dual::new(real(y)?, real(dy)?);
        let z = base.try_pow(&exponent)?;
        assert_eq!(z.value, real(value)?);
        let expected = real(slope)?;
        assert!(
            z.derivative >= expected.next_down().next_down().next_down()
                && z.derivative <= expected.next_up().next_up().next_up(),
            "{x}^{y} expected derivative {expected}, got {}",
            z.derivative
        );
    }
    let x = Dual::constant(dec!(2 as d64));
    let zero = Dual::variable(d64::ZERO);
    assert_eq!(
        x.try_pow(&zero)?,
        Dual::new(d64::ONE, dec!(0.6931471805599453 as d64))
    );
    Ok(())
}

#[test]
fn zeros_and_singularities() -> Result {
    let zero = Dpd32::ZERO;
    let one = Dpd32::ONE;
    let half = Dpd32::parse_exact("0.5")?;
    let two = one + one;
    for z in [zero, -zero] {
        let x = Dual::variable(z);
        let square = x.try_powi(2)?;
        assert_eq!(square, Dual::constant(zero));
        assert_eq!(square.derivative.is_sign_negative(), z.is_sign_negative());
        assert_eq!(x.try_powi(1)?, x);
        assert_eq!(x.try_pow(&Dual::variable(two))?, Dual::constant(zero));
        assert_eq!(x.try_pow(&Dual::variable(one))?, x);
        assert_eq!(
            x.try_pow(&Dual::constant(half))?.derivative,
            Dpd32::INFINITY
        );
        assert_eq!(
            Dual::new(z, -one)
                .try_pow(&Dual::variable(half))?
                .derivative,
            Dpd32::NEG_INFINITY
        );
        assert_eq!(
            Dual::constant(z).try_pow(&Dual::variable(half))?,
            Dual::constant(zero)
        );
        let pole = x.try_powi(-1)?;
        assert!(pole.value.is_infinite() && pole.derivative.is_nan());
        let invalid = x.try_powi(0)?;
        assert!(invalid.value.is_nan() && invalid.derivative.is_nan());
    }
    for x in [Dpd32::INFINITY, Dpd32::NEG_INFINITY, Dpd32::NAN] {
        assert!(Dual::variable(x).try_powi(2)?.derivative.is_nan());
        assert!(Dual::new(one, x).try_powi(1)?.derivative.is_nan());
        assert!(
            Dual::variable(two)
                .try_pow(&Dual::constant(x))?
                .derivative
                .is_nan()
        );
    }
    Ok(())
}

#[test]
fn integer_exponent_stays_exact() -> Result {
    let minus_one = Dual::variable(-d32::ONE);
    let odd = minus_one.try_powi(16_777_217)?;
    assert_eq!(odd.value, -d32::ONE);
    assert_eq!(odd.derivative, dec!(16777220 as d32));
    let min = Dual::variable(-d64::ONE).try_powi(i32::MIN)?;
    assert_eq!(min, Dual::new(d64::ONE, dec!(2147483648 as d64)));
    Ok(())
}

#[test]
fn recover_slope_outside_scalar_range() -> Result {
    let half = Dual::constant(dec!(1.5 as d32));
    let large = Dual::variable(dec!(1e80 as d32));
    let small = Dual::variable(dec!(1e-80 as d32));
    assert_eq!(
        large.try_powi(2)?,
        Dual::new(d32::INFINITY, dec!(2e80 as d32))
    );
    assert_eq!(small.try_powi(2)?, Dual::new(d32::ZERO, dec!(2e-80 as d32)));
    assert_eq!(
        large.try_pow(&half)?,
        Dual::new(d32::INFINITY, dec!(1.5e40 as d32))
    );
    assert_eq!(
        small.try_pow(&half)?,
        Dual::new(d32::ZERO, dec!(1.5e-40 as d32))
    );
    let inverse_square = Dual::new(dec!(1e50 as d32), dec!(1e80 as d32)).try_powi(-2)?;
    assert_eq!(inverse_square.derivative, dec!(-2e-70 as d32));
    let constant = Dual::constant(large.value).try_powi(2)?;
    assert_eq!(constant, Dual::constant(d32::INFINITY));
    let exponent = Dual::new(dec!(-2 as d32), dec!(1e80 as d32));
    let result = Dual::constant(large.value).try_pow(&exponent)?;
    assert_eq!(result, Dual::new(d32::ZERO, dec!(1.842068e-78 as d32)));
    Ok(())
}

#[cfg(all(feature = "apd", feature = "apr"))]
#[test]
fn decimal_and_exact_rational() -> Result {
    use numkit::{Decimal, Rational};

    let x = Dual::variable(Decimal::from(-2));
    assert_eq!(
        x.try_powi(-2)?,
        Dual::new(Decimal::new(25, 2), Decimal::new(25, 2))
    );
    assert_eq!(
        x.try_pow(&Dual::constant(Decimal::from(3)))?,
        Dual::new(Decimal::from(-8), Decimal::from(12))
    );
    let x = Dual::new(Decimal::from(2), Decimal::new(1, -100_000_000));
    let y = Dual::variable(Decimal::from(2));
    assert_eq!(x.try_pow(&y)?.derivative, Decimal::new(4, -100_000_000));
    let x = Dual::new(Rational::new(-3, 2)?, Rational::new(2, 7)?);
    assert_eq!(
        x.checked_powi(-3)?,
        Dual::new(Rational::new(-8, 27)?, Rational::new(-32, 189)?)
    );
    let z = Dual::variable(Rational::ZERO);
    assert_eq!(z.checked_powi(0)?, Dual::constant(Rational::ONE));
    assert_eq!(z.checked_powi(1)?, z);
    assert_eq!(z.checked_powi(2)?, Dual::constant(Rational::ZERO));
    assert_eq!(z.checked_powi(-1), Err(ConversionError::DivisionByZero));
    // The allocator cannot hold 2^(10^6 i32::MAX).
    let long = Rational::from_integer(2).checked_powi(1_000_000)?;
    let long = Dual::variable(long);
    assert_eq!(long.checked_powi(i32::MAX), Err(ConversionError::Range));
    Ok(())
}

#[cfg(feature = "apd")]
#[test]
fn decimal_square_extreme_slopes() -> Result {
    use numkit::Decimal;

    for exponent in [-600_000_000_000_000_000i64, 600_000_000_000_000_000] {
        let value: Decimal = format!("1e{exponent}").parse().unwrap();
        let x = Dual::variable(value);
        let expected: Decimal = format!("2e{exponent}").parse().unwrap();
        assert_eq!(x.try_powi(2)?.derivative, expected);
        assert_eq!(
            x.try_pow(&Dual::constant(Decimal::from(2)))?.derivative,
            expected
        );
    }
    Ok(())
}
