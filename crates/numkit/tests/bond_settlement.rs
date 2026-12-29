//! Settlement at a fraction of a regular coupon period.
#![cfg(feature = "alloc")]
use numkit::{
    Context, ConversionError, Decimal as D, Fixed64, FixedCouponBond, Interval, Rational as Q,
    RootStop, Rounding,
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn exact_rational_schedule() -> Test {
    // Set q = (a/10)^d. For elapsed n/d the cash at t discounts
    // by (10/a)^(dt-n). Form each discounted payment separately.
    let mut guard = Context::new(72)?;
    for (n, d) in [(0u32, 1u32), (1, 2), (1, 3), (2, 3), (6, 7)] {
        let elapsed = Q::new(n.into(), d.into())?;
        for a in [9i128, 10, 11] {
            let rate = D::new(a.pow(d) - 10i128.pow(d), d as i32);
            for periods in [1, 4, 17] {
                for amount in [0i128, 7] {
                    let bond = FixedCouponBond::new(D::from(100), D::from(amount), periods)?;
                    let quote = bond.settlement_bounds(&rate, &elapsed, 38)?;
                    let mut dirty = Q::ZERO;
                    for t in 1..=periods {
                        let mut pv =
                            Q::from_integer(if t == periods { 100 + amount } else { amount });
                        for _ in 0..d * t - n {
                            pv *= Q::new(10, a as u128)?;
                        }
                        dirty += pv;
                    }
                    let accrued = Q::from_integer(amount) * &elapsed;
                    let clean = &dirty - &accrued;
                    for (enclosure, oracle) in [
                        (quote.dirty, dirty),
                        (quote.clean, clean),
                        (quote.accrued, accrued),
                    ] {
                        assert!(enclosure.encloses(Interval::from_rational(&oracle, &mut guard)?));
                        assert!(enclosure.width_with(&mut guard)? < D::new(1, 26));
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn actual_days_and_independent_arb_bounds() -> Test {
    let bond = FixedCouponBond::new(D::from(1000), D::from(30), 10)?;
    let quote = bond.settlement_bounds(&D::new(3, 2), &Q::new(30, 182)?, 45)?;
    // python-flint 0.9.0 at 400 bits. Sum each cash payment divided
    // by (103/100)^(t-30/182), then subtract 30 * (30/182) for clean.
    for (value, lo, hi, cents) in [
        (
            quote.dirty,
            "1004.88421914118942896119452319275163770009388590282973676007758",
            "1004.88421914118942896119452319275163770009388590282973676007759",
            100488,
        ),
        (
            quote.clean,
            "999.93916419613448390624946824769669264514883095777479170513253",
            "999.93916419613448390624946824769669264514883095777479170513254",
            99994,
        ),
    ] {
        assert!(value.encloses(Interval::new(lo.parse()?, hi.parse()?)?));
        assert_eq!(
            value.try_round_to::<Fixed64<2>>(Rounding::HalfEven)?,
            Some(Fixed64::from_raw(cents))
        );
    }
    Ok(())
}

#[test]
fn yield_brackets_and_uncertain_sign() -> Test {
    let bond = FixedCouponBond::new(D::from(111), D::from(10), 1)?;
    let half = Q::new(1, 2)?;
    let yield_rate = D::new(21, 2);
    // The total cash payment is 121, discounted by sqrt(1.21).
    let quote = bond.settlement_bounds(&yield_rate, &half, 20)?;
    assert_eq!(quote.dirty, Interval::singleton(D::from(110))?);
    assert_eq!(quote.accrued, Interval::singleton(D::from(5))?);
    assert_eq!(quote.clean, Interval::singleton(D::from(105))?);
    let root = bond.yield_from_clean_price(&D::from(105), &half, D::ZERO, D::new(42, 2), 20, 8)?;
    assert_eq!(root.stop, RootStop::Exact);
    assert_eq!(root.lower, yield_rate);
    assert_eq!(root.upper, yield_rate);
    assert_eq!(root.iterations, 1);
    let b =
        bond.yield_from_clean_price(&D::from(105), &half, -D::ONE + D::new(5, 1), D::ONE, 30, 40)?;
    assert_eq!(b.stop, RootStop::Limit);
    assert!(b.lower < yield_rate && b.upper > yield_rate && &b.upper - &b.lower < D::new(2, 12));
    let zero = FixedCouponBond::new(D::from(100), D::ZERO, 1)?;
    let low =
        zero.yield_from_clean_price(&D::from(94), &Q::new(1, 3)?, D::ZERO, D::new(2, 1), 2, 10)?;
    assert_eq!(low.stop, RootStop::UncertainSign);
    assert_eq!((low.lower, low.upper), (D::ZERO, D::new(2, 1)));
    Ok(())
}

#[test]
fn coupon_date_and_validation() -> Test {
    use ConversionError::{Invalid, NonFinite, Range};
    let bond = FixedCouponBond::new(D::from(100), D::from(5), 8)?;
    let q = bond.settlement_bounds(&D::new(5, 2), &Q::ZERO, 16)?;
    assert_eq!(q.clean, q.dirty);
    assert_eq!(q.clean, Interval::singleton(D::from(100))?);
    assert_eq!(q.accrued, Interval::singleton(D::ZERO)?);
    for (y, f, p, reason) in [
        (-D::ONE, Q::ZERO, 8, Invalid),
        (D::NAN, Q::ZERO, 8, NonFinite),
        (D::ZERO, -Q::ONE, 8, Invalid),
        (D::ZERO, Q::ONE, 8, Invalid),
        (D::ZERO, Q::ZERO, 0, Range),
    ] {
        assert_eq!(bond.settlement_bounds(&y, &f, p), Err(reason));
    }
    assert_eq!(
        bond.yield_from_clean_price(&D::NAN, &Q::ZERO, D::ZERO, D::ONE, 16, 2),
        Err(NonFinite)
    );
    assert_eq!(
        bond.yield_from_clean_price(&D::ONE, &Q::ZERO, D::ONE, D::ZERO, 16, 2),
        Err(Invalid)
    );
    assert_eq!(
        bond.yield_from_clean_price(&D::from(500), &Q::ZERO, D::ZERO, D::ONE, 16, 2),
        Err(Invalid)
    );
    Ok(())
}

#[test]
fn fraction_size_and_yield_endpoint_decisions() -> Test {
    use numkit::{BigInt, BigUint};
    let bond = FixedCouponBond::new(D::from(100), D::ZERO, 1)?;
    let fraction = |shift: usize| Q::from_ratio(BigInt::from(1), BigUint::from(1u8) << shift);
    // Fractions past 8,192 bits (> 128 limbs) work at zero and nonzero yields.
    let ok = bond.settlement_bounds(&D::ZERO, &fraction(10_000)?, 4)?;
    assert_eq!(ok.dirty, Interval::singleton(D::from(100))?);
    let nz = bond.settlement_bounds(&D::new(5, 2), &fraction(10_000)?, 16)?;
    let mut check16 = Context::new(30)?;
    assert!(nz.dirty.as_bounds().0 <= &D::new(952380952380953, 13));
    assert!(nz.dirty.as_bounds().1 >= &D::new(952380952380952, 13));
    assert!(nz.dirty.width_with(&mut check16)? < D::new(1, 11));
    let mut guard = Context::new(40)?;
    let coupon_bond = FixedCouponBond::new(D::from(100), D::from(5), 10)?;
    let wide = coupon_bond.settlement_bounds(&D::new(5, 2), &Q::new(1, 3)?, 4097)?;
    assert!(wide.clean.width_with(&mut Context::new(5000)?)? < D::new(1, 4090));
    assert!(
        !wide
            .dirty
            .encloses(Interval::from_rational(&Q::from_integer(100), &mut guard)?)
    );
    // Precision 4097 on zero coupon at r = 2 encloses 100/3 to > 4090 digits.
    let third = bond.settlement_bounds(&D::from(2), &Q::ZERO, 4097)?;
    let mut check = Context::new(4100)?;
    assert!(
        third
            .dirty
            .encloses(Interval::from_rational(&Q::new(100, 3)?, &mut check)?)
    );
    assert!(third.dirty.width_with(&mut check)? < D::new(1, 4090));

    // Periods past 10,000 including u32::MAX.
    let long = FixedCouponBond::new(D::from(100), D::from(5), u32::MAX)?;
    let quote = long.settlement_bounds(&D::new(5, 2), &Q::new(1, 2)?, 30)?;
    assert!(
        Interval::new(
            "102.46950765959598383221".parse()?,
            "102.46950765959598383222".parse()?,
        )?
        .encloses(quote.dirty)
    );
    assert_eq!(quote.accrued, Interval::singleton(D::new(25, 1))?);
    assert!(
        Interval::new(
            "99.96950765959598383221".parse()?,
            "99.96950765959598383222".parse()?,
        )?
        .encloses(quote.clean)
    );

    let third_q = Q::new(1, 3)?;
    // With two significant digits, the lower endpoint price at 10%
    // straddles 94. No bracket has been certified yet.
    assert_eq!(
        bond.yield_from_clean_price(&D::from(94), &third_q, D::new(1, 1), D::new(2, 1), 2, 20),
        Err(ConversionError::Inexact)
    );
    let exact = bond.yield_from_clean_price(&D::from(100), &third_q, D::ZERO, D::ONE, 4, 0)?;
    assert_eq!(exact.stop, RootStop::Exact);
    assert_eq!(
        (exact.lower, exact.upper, exact.iterations),
        (D::ZERO, D::ZERO, 0)
    );
    let budget =
        bond.yield_from_clean_price(&D::from(94), &third_q, D::ZERO, D::new(2, 1), 16, 0)?;
    assert_eq!(budget.stop, RootStop::Limit);
    assert_eq!(
        (budget.lower, budget.upper, budget.iterations),
        (D::ZERO, D::new(2, 1), 0)
    );
    Ok(())
}
