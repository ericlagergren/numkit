//! Exponential and logarithm derivatives with independent seeds.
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
            let ten = $t::parse_exact("10")?;
            let x = Dual::variable(two);
            let e = x.try_exp2()?;
            assert_eq!(e.value, two + two);
            assert_eq!(e.derivative, e.value * two.try_ln()?);
            let t = x.try_exp10()?;
            assert_eq!(t.value, ten * ten);
            assert_eq!(t.derivative, t.value * ten.try_ln()?);
            assert_eq!(e.try_log2()?.value, two);
            assert_eq!(t.try_log10()?.value, two);
            assert_eq!(x.try_log2()?, x.try_log(&Dual::constant(two))?);
            assert_eq!(x.try_log10()?, x.try_log(&Dual::constant(ten))?);
            assert_eq!(x.try_log(&x)?, Dual::constant(one));
        })+};
    }
    check!(
        Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
    );
    Ok(())
}

#[test]
fn analytic_log_slopes() -> Result {
    // Evaluated independently with mpmath at 110 digits. The derivative
    // allows for the rounded scalar logarithms and intermediate operations.
    for (x, dx, b, db, value, slope) in [
        (
            "1.75",
            "-2.25",
            "0.875",
            "1.5",
            "-4.190893069684432",
            "-44.1744350733407",
        ),
        (
            "0.125",
            "3",
            "1.75",
            "-0.125",
            "-3.71583787754",
            "42.41228271330689",
        ),
        (
            "1.000000001",
            "0",
            "2.25",
            "1",
            "1.23315173057164e-9",
            "-6.758503072765165e-10",
        ),
        (
            "0.27",
            "-0.13",
            "1.00000000001",
            "0.031",
            "-130933331999.0309",
            "4.058933291468182e20",
        ),
        (
            "1.125",
            "1",
            "0.5",
            "0",
            "-0.1699250014423124",
            "-1.282395591901301",
        ),
    ] {
        let real = d64::parse_exact;
        let arg = Dual::new(real(x)?, real(dx)?);
        let base = Dual::new(real(b)?, real(db)?);
        let z = arg.try_log(&base)?;
        assert_eq!(z.value, real(value)?);
        let expected = real(slope)?;
        assert!(
            z.derivative >= expected.next_down().next_down().next_down()
                && z.derivative <= expected.next_up().next_up().next_up(),
            "log({x}, {b}) expected derivative {expected}, got {}",
            z.derivative
        );
    }
    Ok(())
}

#[test]
fn domain_and_nonfinite_seeds() -> Result {
    let one = d64::ONE;
    let two = Dual::variable(one + one);
    for v in [-one, d64::ZERO, -d64::ZERO, d64::INFINITY, d64::NAN] {
        let x = Dual::variable(v);
        assert!(x.try_log2()?.derivative.is_nan());
        assert!(x.try_log10()?.derivative.is_nan());
        assert!(x.try_log(&two)?.derivative.is_nan());
        assert!(two.try_log(&x)?.derivative.is_nan());
    }
    assert!(two.try_log(&Dual::constant(one))?.derivative.is_nan());
    let bad = Dual::new(two.value, d64::INFINITY);
    assert_eq!(bad.try_log2()?.value, one);
    assert!(bad.try_log2()?.derivative.is_nan());
    assert!(two.try_log(&bad)?.derivative.is_nan());
    assert!(bad.try_exp2()?.derivative.is_nan());
    assert!(bad.try_exp10()?.derivative.is_nan());
    Ok(())
}

#[test]
fn slopes_survive_extreme_intermediates() -> Result {
    let small = Dual::new(dec!(1e-100 as d32), dec!(1e90 as d32));
    // Both seed ratios overflow, but log_x(x) is constant.
    assert_eq!(small.try_log(&small)?, Dual::constant(d32::ONE));
    let x = Dual::new(dec!(1e-96 as d32), dec!(10 as d32));
    assert_eq!(x.try_log10()?.derivative, dec!(4.342945e96 as d32));
    let overflow = Dual::new(dec!(100 as d32), dec!(1e-20 as d32)).try_exp10()?;
    assert_eq!(overflow.value, d32::INFINITY);
    assert_eq!(overflow.derivative, dec!(2.302585e80 as d32));
    let tiny = Dual::new(dec!(-120 as d32), dec!(1e30 as d32)).try_exp10()?;
    assert_eq!(tiny, Dual::new(d32::ZERO, dec!(2.302585e-90 as d32)));
    let constant = Dual::constant(dec!(500 as d32)).try_exp2()?;
    assert_eq!(constant, Dual::constant(d32::INFINITY));
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn decimal_separated_seeds() -> Result {
    use numkit::Decimal;
    let two = Decimal::from(2);
    let x = Dual::variable(two.clone());
    assert_eq!(x.try_exp2()?.value, Decimal::from(4));
    assert_eq!(x.try_exp10()?.value, Decimal::from(100));
    assert_eq!(x.try_log2()?.value, Decimal::ONE);
    assert_eq!(
        x.try_log10()?,
        x.try_log(&Dual::constant(Decimal::from(10)))?
    );
    let wide = Dual::variable(
        "2.31415926535897932384626433832795028841971693993751"
            .parse::<Decimal>()
            .unwrap(),
    );
    assert_eq!(wide.try_log(&wide)?, Dual::constant(Decimal::ONE));
    let big = Dual::new(two.clone(), Decimal::new(1, -100_000_000));
    let zero = Dual::constant(two);
    assert_eq!(big.try_log(&x)?, big.try_log(&zero)?);
    assert_eq!(x.try_log(&big)?, zero.try_log(&big)?);
    Ok(())
}
