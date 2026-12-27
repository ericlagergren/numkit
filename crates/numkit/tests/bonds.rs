//! Periodic coupon prices and normalized derivatives.
#![cfg(feature = "alloc")]

use numkit::{
    Context, ConversionError, Decimal, FixedCouponBond, Rational, RootStop, Rounding, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn par_and_zero_coupon() -> Test {
    let mut cx = Context::new(20)?;
    let face = Decimal::from(100);
    let bond = FixedCouponBond::new(face.clone(), Decimal::from(5), 30)?;
    let y = Decimal::new(5, 2);
    assert_eq!(bond.price(&y, &mut cx)?, face);
    let bracket = bond.yield_to_maturity(&face, Decimal::ZERO, Decimal::new(1, 1), 10)?;
    assert_eq!(bracket.stop, RootStop::Exact);
    assert_eq!(bracket.lower, y);
    assert_eq!(bracket.upper, y);
    let zero = FixedCouponBond::new(face, Decimal::ZERO, 4)?;
    let m = zero.measures(&Decimal::new(25, 2), &mut cx)?;
    assert_eq!(m.price, Decimal::new(4096, 2));
    assert_eq!(m.macaulay_duration, Decimal::from(4));
    assert_eq!(m.modified_duration, Decimal::new(32, 1));
    assert_eq!(m.convexity, Decimal::new(128, 1));
    Ok(())
}

#[test]
fn reference_fractions() -> Test {
    // Independent direct discounted sums, including a negative yield.
    for periods in [1u32, 2, 9, 30] {
        for coupon in [0i128, 7] {
            let bond = FixedCouponBond::new(Decimal::from(100), Decimal::from(coupon), periods)?;
            for r in [-15i128, 0, 3, 12, 107] {
                let y = Decimal::new(r, 2);
                let q = Rational::new(100 + r, 100)?;
                let (mut p, mut d, mut c) = (Rational::ZERO, Rational::ZERO, Rational::ZERO);
                let mut df = Rational::ONE;
                for t in 1..=periods {
                    df = df.checked_div(&q)?;
                    let cash = if t == periods { coupon + 100 } else { coupon };
                    let pv = &df * Rational::from_integer(cash);
                    let time = i128::from(t);
                    p += &pv;
                    d += &pv * Rational::from_integer(time);
                    c += &pv * Rational::from_integer(time * (time + 1));
                }
                let duration = d.checked_div(&p)?;
                let modified = duration.checked_div(&q)?;
                let convexity = c.checked_div(&p)?.checked_div(&q)?.checked_div(&q)?;
                for mode in [
                    Rounding::Floor,
                    Rounding::Ceiling,
                    Rounding::HalfEven,
                    Rounding::ZeroFiveUp,
                ] {
                    for prec in [3, 19] {
                        let mut cx = Context::new(prec)?.with_rounding(mode);
                        cx.raise(Status::OVERFLOW);
                        let m = bond.measures(&y, &mut cx)?;
                        assert_eq!(m.price, bond.price(&y, &mut cx)?);
                        assert_eq!(m.price, p.to_decimal(&mut cx));
                        assert_eq!(m.macaulay_duration, duration.to_decimal(&mut cx));
                        assert_eq!(m.modified_duration, modified.to_decimal(&mut cx));
                        assert_eq!(m.convexity, convexity.to_decimal(&mut cx));
                        assert!(cx.status().contains(Status::OVERFLOW));
                        assert_eq!(cx.rounding, mode);
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn recover_price_with_bracket() -> Test {
    let bond = FixedCouponBond::new(Decimal::from(100), Decimal::from(3), 12)?;
    for amount in [78, 148] {
        let price = Decimal::from(amount);
        let bracket =
            bond.yield_to_maturity(&price, Decimal::new(-2, 1), Decimal::new(2, 1), 40)?;
        let mut cx = Context::new(24)?;
        assert!(bond.price(&bracket.lower, &mut cx)? >= price);
        assert!(bond.price(&bracket.upper, &mut cx)? <= price);
        assert!(bracket.upper - bracket.lower < Decimal::new(1, 12));
    }
    let stopped = bond.yield_to_maturity(&Decimal::from(90), Decimal::ZERO, Decimal::ONE, 0)?;
    assert_eq!(stopped.stop, RootStop::Limit);
    Ok(())
}

#[test]
fn invalid_and_resource_limits() -> Test {
    let one = Decimal::ONE;
    let zero = Decimal::ZERO;
    assert_eq!(
        FixedCouponBond::new(one.clone(), zero.clone(), 0),
        Err(ConversionError::Invalid)
    );
    assert_eq!(
        FixedCouponBond::new(zero.clone(), one.clone(), 1),
        Err(ConversionError::Invalid)
    );
    assert_eq!(
        FixedCouponBond::new(one.clone(), -&one, 1),
        Err(ConversionError::Invalid)
    );
    assert_eq!(
        FixedCouponBond::new(one.clone(), Decimal::NAN, 1),
        Err(ConversionError::NonFinite)
    );
    assert_eq!(
        FixedCouponBond::new(one.clone(), zero.clone(), 10_001),
        Err(ConversionError::Range)
    );
    assert_eq!(
        FixedCouponBond::new(Decimal::new(1, i32::MIN), one.clone(), 1),
        Err(ConversionError::Range)
    );
    let b = FixedCouponBond::new(one.clone(), zero.clone(), 1)?;
    let mut cx = Context::UNLIMITED;
    assert_eq!(b.measures(&-&one, &mut cx), Err(ConversionError::Invalid));
    assert_eq!(
        b.price(&Decimal::INFINITY, &mut cx),
        Err(ConversionError::NonFinite)
    );
    assert_eq!(
        b.price(&Decimal::from(2), &mut cx),
        Err(ConversionError::Inexact)
    );
    assert_eq!(
        b.yield_to_maturity(&zero, zero.clone(), one.clone(), 1),
        Err(ConversionError::Invalid)
    );
    assert_eq!(
        b.yield_to_maturity(&Decimal::from(2), zero, one, 1),
        Err(ConversionError::Invalid)
    );
    Ok(())
}
