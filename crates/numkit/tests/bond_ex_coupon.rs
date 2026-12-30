//! Ex-coupon settlement, signed accrual and clean-price yield brackets.
#![cfg(feature = "alloc")]

use numkit::{
    BigInt, BigUint, Context, ConversionError,
    CouponEntitlement::{Cum, Ex},
    Decimal as D, FixedCouponBond, Interval, Rational as Q, RootStop,
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn exact_discounted_payments_and_cum_regressions() -> Test {
    let mut guard = Context::new(80)?;
    let mut count = 0;
    for (n, d) in [(0u32, 1u32), (1, 2), (1, 3), (2, 3), (6, 7)] {
        let elapsed = Q::new(n.into(), d.into())?;
        for a in [8i128, 10, 11] {
            // q = (a/10)^d, so every payment has a rational discount.
            let rate = D::new(a.pow(d) - 10i128.pow(d), d as i32);
            let step = Q::new(10, a as u128)?;
            for periods in [1, 2, 9] {
                for cash in [0i128, 3, 7] {
                    let bond = FixedCouponBond::new(D::from(100), D::from(cash), periods)?;
                    let cum = bond.settlement_bounds(&rate, &elapsed, 38)?;
                    let legacy = bond.settlement_bounds_with(&rate, &elapsed, Cum, 38)?;
                    assert_eq!(legacy, cum);
                    let quote = bond.settlement_bounds_with(&rate, &elapsed, Ex, 38)?;
                    if cash == 0 {
                        assert_eq!(quote, cum);
                    }
                    let mut dirty = Q::ZERO;
                    for t in 1..=periods {
                        let principal = if t == periods { 100 } else { 0 };
                        let coupon = if t == 1 { 0 } else { cash };
                        let mut pv = Q::from_integer(principal + coupon);
                        for _ in 0..d * t - n {
                            pv *= &step;
                        }
                        dirty += pv;
                    }
                    let accrued = Q::from_integer(cash) * (&elapsed - Q::ONE);
                    let clean = &dirty - &accrued;
                    let mut next = Q::from_integer(cash);
                    for _ in 0..d - n {
                        next *= &step;
                    }
                    let spread = quote.clean.sub_with(&cum.clean, &mut guard)?;
                    for (range, value) in [
                        (quote.dirty, dirty),
                        (quote.accrued, accrued),
                        (quote.clean, clean),
                        (spread, Q::from_integer(cash) - next),
                    ] {
                        let expected = Interval::from_rational(&value, &mut guard)?;
                        assert!(range.encloses(expected));
                        assert!(range.width_with(&mut guard)? < D::new(1, 22));
                    }
                    count += 1;
                }
            }
        }
    }
    assert_eq!(count, 135);
    Ok(())
}

#[test]
fn retain_principal_and_exact_unelapsed_fraction() -> Test {
    let bond = FixedCouponBond::new(D::from(100), D::from(3), 1)?;
    let half = Q::new(1, 2)?;
    let q = bond.settlement_bounds_with(&D::new(21, 2), &half, Ex, 24)?;
    let mut guard = Context::new(64)?;
    let dirty = Interval::from_rational(&Q::new(1000, 11)?, &mut guard)?;
    let clean = Interval::from_rational(&Q::new(2033, 22)?, &mut guard)?;
    assert!(q.dirty.encloses(dirty));
    assert!(q.clean.encloses(clean));
    assert_eq!(q.accrued, Interval::singleton(D::new(-15, 1))?);
    let last = Q::ONE - Q::new(1, 10u128.pow(30))?;
    let q = bond.settlement_bounds_with(&D::ZERO, &last, Ex, 4)?;
    assert_eq!(q.accrued, Interval::singleton(D::new(-3, 30))?);
    let q = bond.settlement_bounds_with(&D::ZERO, &Q::ZERO, Ex, 4)?;
    assert_eq!(q.accrued, Interval::singleton(D::from(-3))?);
    assert_eq!(q.dirty, Interval::singleton(D::from(100))?);
    assert_eq!(q.clean, Interval::singleton(D::from(103))?);
    // A large coupon would swamp the last principal if present values
    // were rounded independently before discounting the coupon away.
    let bond = FixedCouponBond::new(D::new(1, 30), D::new(1, -30), 1)?;
    let q = bond.settlement_bounds_with(&D::ZERO, &half, Ex, 4)?;
    assert_eq!(q.dirty, Interval::singleton(D::new(1, 30))?);
    // No rational expansion of the cash amounts is required.
    let small = D::new(1, 1_000_000_000);
    let bond = FixedCouponBond::new(small.clone(), D::new(2, 1_000_000_000), 1)?;
    let q = bond.settlement_bounds_with(&D::ZERO, &half, Ex, 4)?;
    assert_eq!(q.dirty, Interval::singleton(small.clone())?);
    assert_eq!(q.accrued, Interval::singleton(-small)?);
    Ok(())
}

#[test]
fn decreasing_clean_price_and_yield_inversion() -> Test {
    let bond = FixedCouponBond::new(D::from(121), D::from(6), 1)?;
    let half = Q::new(1, 2)?;
    let target = D::from(113);
    let rate = D::new(21, 2);
    let rates = D::ZERO..=D::new(42, 2);
    let root = bond.yield_from_clean_price_with(&target, &half, Ex, rates, 20, 8)?;
    assert_eq!(root.stop, RootStop::Exact);
    assert_eq!(root.lower, rate);
    assert_eq!(root.upper, rate);
    assert_eq!(root.iterations, 1);
    let rates = rate.clone()..=D::ONE;
    let root = bond.yield_from_clean_price_with(&target, &half, Ex, rates, 20, 0)?;
    assert_eq!(root.stop, RootStop::Exact);
    assert_eq!(root.iterations, 0);
    let range = D::ZERO..=D::ONE;
    let b = bond.yield_from_clean_price_with(&target, &half, Ex, range, 30, 40)?;
    assert_eq!(b.stop, RootStop::Limit);
    assert!(b.lower < rate && b.upper > rate);
    assert!(b.upper - b.lower < D::new(1, 11));
    let range = D::ZERO..=D::ONE;
    let explicit = bond.yield_from_clean_price_with(&target, &half, Cum, range, 16, 20)?;
    let legacy = bond.yield_from_clean_price(&target, &half, D::ZERO, D::ONE, 16, 20)?;
    assert_eq!(explicit, legacy);
    let longer = FixedCouponBond::new(D::from(100), D::from(7), 6)?;
    let elapsed = Q::new(2, 3)?;
    let mut last = D::INFINITY;
    for r in [-25, 0, 21, 100, 500] {
        let quote = longer.settlement_bounds_with(&D::new(r, 2), &elapsed, Ex, 30)?;
        let (lo, hi) = quote.clean.into_bounds();
        assert!(hi < last);
        last = lo;
    }
    Ok(())
}

#[test]
fn ambiguous_signs_and_invalid_inputs() -> Test {
    use ConversionError::{Inexact, Invalid, NonFinite, Range};
    let bond = FixedCouponBond::new(D::from(100), D::from(3), 1)?;
    let half = Q::new(1, 2)?;
    let quote = D::from(92);
    let high = D::new(42, 2);
    let range = D::ZERO..=high.clone();
    let b = bond.yield_from_clean_price_with(&quote, &half, Ex, range, 2, 8)?;
    assert_eq!(b.stop, RootStop::UncertainSign);
    assert_eq!((b.lower, b.upper), (D::ZERO, high.clone()));
    let range = D::new(21, 2)..=high;
    let endpoint = bond.yield_from_clean_price_with(&quote, &half, Ex, range, 2, 8);
    assert_eq!(endpoint, Err(Inexact));
    for (price, lower, upper, error) in [
        (D::NAN, D::ZERO, D::ONE, NonFinite),
        (quote.clone(), D::ZERO, D::INFINITY, NonFinite),
        (quote.clone(), -D::ONE, D::ONE, Invalid),
        (quote, D::ONE, D::ZERO, Invalid),
        (D::new(15, 1), D::ZERO, D::ONE, Invalid),
        (D::from(200), D::ZERO, D::ONE, Invalid),
    ] {
        let result = bond.yield_from_clean_price_with(&price, &half, Ex, lower..=upper, 20, 8);
        assert_eq!(result, Err(error));
    }
    for (rate, elapsed, p, error) in [
        (D::NAN, Q::ZERO, 8, NonFinite),
        (-D::ONE, Q::ZERO, 8, Invalid),
        (D::ZERO, -Q::ONE, 8, Invalid),
        (D::ZERO, Q::ONE, 8, Invalid),
        (D::ZERO, Q::ZERO, 0, Range),
    ] {
        let result = bond.settlement_bounds_with(&rate, &elapsed, Ex, p);
        assert_eq!(result, Err(error));
    }
    // Fractions > 8,192 bits, precision > 4,096, and periods > 10,000 (up to u32::MAX) all succeed.
    let oversized = Q::from_ratio(BigInt::from(1), BigUint::from(1u8) << 10_000usize)?;
    let ex_tiny = bond.settlement_bounds_with(&D::ZERO, &oversized, Ex, 8)?;
    assert_eq!(ex_tiny.dirty, Interval::singleton(D::from(100))?);
    assert!(ex_tiny.accrued.as_bounds().1 < &D::ZERO);
    let nz_tiny = bond.settlement_bounds_with(&D::new(5, 2), &oversized, Ex, 16)?;
    assert!(nz_tiny.dirty.as_bounds().0 >= &D::ZERO);

    let wide = bond.settlement_bounds_with(&D::from(2), &Q::ZERO, Ex, 4097)?;
    let mut check = Context::new(4100)?;
    assert!(
        wide.dirty
            .encloses(Interval::from_rational(&Q::new(100, 3)?, &mut check)?)
    );
    assert!(wide.dirty.width_with(&mut check)? < D::new(1, 4090));

    let long = FixedCouponBond::new(D::from(100), D::from(5), u32::MAX)?;
    let half = Q::new(1, 2)?;
    let rate = D::new(5, 2);
    let cum = long.settlement_bounds_with(&rate, &half, Cum, 30)?;
    let ex = long.settlement_bounds_with(&rate, &half, Ex, 30)?;
    let spread = ex.clean.sub_with(&cum.clean, &mut Context::new(40)?)?;
    // C * (1 - q^(-1/2)) = 5 * (1 - 1 / sqrt(1.05))
    let q_hi = Interval::new(
        "0.12049963525733410322".parse()?,
        "0.12049963525733410323".parse()?,
    )?;
    assert!(q_hi.encloses(spread));
    Ok(())
}
