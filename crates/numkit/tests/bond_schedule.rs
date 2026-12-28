//! Independently discounted fixed-coupon schedules with two irregular ends.
#![cfg(feature = "alloc")]

use numkit::{
    BigInt, BigUint, Context, ConversionError,
    CouponEntitlement::{Cum, Ex},
    Decimal as D, FirstCouponPeriod, FixedCouponBond, Interval, Rational as Q, RootStop,
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn exact_mixed_schedules() -> Test {
    let mut guard = Context::new(80)?;
    let mut count = 0;
    // L = a/2, f = n/2 and H = b/3. Take q = (r/10)^12 so that
    // each payment time is an integer number of twelfths.
    for a in [1u32, 2, 3] {
        let length = Q::new(a.into(), 2)?;
        for n in [0u32, 1] {
            let elapsed = Q::new(n.into(), 2)?;
            let first_time = 3 * a * (2 - n);
            let cum = FirstCouponPeriod::new(length.clone(), elapsed.clone(), Cum)?;
            let ex = FirstCouponPeriod::new(length.clone(), elapsed.clone(), Ex)?;
            for b in [1u32, 4, 6] {
                let last = Q::new(b.into(), 3)?;
                for r in [9i128, 10, 11] {
                    let rate = D::new(r.pow(12) - 10i128.pow(12), 12);
                    let step = Q::new(10, r as u128)?;
                    for periods in [2, 5] {
                        for cash in [0i128, 6] {
                            let face = D::from(100);
                            let bond = FixedCouponBond::new(face, D::from(cash), periods)?;
                            let c = Q::from_integer(cash);
                            let upcoming = &c * &length;
                            let mut later = Q::ZERO;
                            for k in 2..=periods {
                                let (mut amount, offset) = if k == periods {
                                    let due = Q::from_integer(100) + &c * &last;
                                    (due, 12 * (k - 2) + 4 * b)
                                } else {
                                    (c.clone(), 12 * (k - 1))
                                };
                                for _ in 0..first_time + offset {
                                    amount *= &step;
                                }
                                later += amount;
                            }
                            for (right, first) in [(Cum, &cum), (Ex, &ex)] {
                                let quote = bond.schedule_bounds(&rate, first, &last, 38)?;
                                let mut dirty = later.clone();
                                let mut accrued = &upcoming * &elapsed;
                                if right == Cum {
                                    let mut payment = upcoming.clone();
                                    for _ in 0..first_time {
                                        payment *= &step;
                                    }
                                    dirty += payment;
                                } else {
                                    accrued -= &upcoming;
                                }
                                let clean = &dirty - &accrued;
                                for (range, value) in [
                                    (quote.dirty, dirty),
                                    (quote.accrued, accrued),
                                    (quote.clean, clean),
                                ] {
                                    let target = Interval::from_rational(&value, &mut guard)?;
                                    assert!(range.encloses(target));
                                    assert!(range.width_with(&mut guard)? < D::new(1, 21));
                                }
                                count += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    assert_eq!(count, 432);
    Ok(())
}

#[test]
fn two_dates_with_and_without_upcoming_coupon() -> Test {
    let half = Q::new(1, 2)?;
    let rate = D::new(21, 2);
    for (face, right, price) in [(D::from(118), Ex, 103), (D::new(1147, 1), Cum, 100)] {
        let bond = FixedCouponBond::new(face, D::from(6), 2)?;
        let period = FirstCouponPeriod::new(half.clone(), Q::ZERO, right)?;
        let q = bond.schedule_bounds(&rate, &period, &half, 20)?;
        // With Ex the only transfer is 118 + 3 one full period away.
        assert_eq!(q.dirty, Interval::singleton(D::from(100))?);
        let price = D::from(price);
        assert_eq!(q.clean, Interval::singleton(price.clone())?);
        let rates = D::ZERO..=D::new(42, 2);
        let root = bond.yield_from_schedule_clean_price(&price, &period, &half, rates, 20, 8)?;
        assert_eq!(root.stop, RootStop::Exact);
        assert_eq!(root.iterations, 1);
        assert_eq!(root.lower, rate);
        assert_eq!(root.upper, rate);
        let rates = D::ZERO..=D::ONE;
        let b = bond.yield_from_schedule_clean_price(&price, &period, &half, rates, 20, 24)?;
        assert_eq!(b.stop, RootStop::Limit);
        assert!(b.lower < rate && b.upper > rate);
    }
    Ok(())
}

#[test]
fn one_date_accrues_the_single_final_coupon_once() -> Test {
    let bond = FixedCouponBond::new(D::from(121), D::from(22), 1)?;
    let length = Q::new(3, 2)?;
    let rate = D::new(21, 2);
    for (right, accrued, dirty) in [(Cum, 22, 140), (Ex, -11, 110)] {
        let first = FirstCouponPeriod::new(length.clone(), Q::new(2, 3)?, right)?;
        let q = bond.schedule_bounds(&rate, &first, &length, 20)?;
        assert_eq!(q, bond.first_coupon_bounds(&rate, &first, 20)?);
        assert_eq!(q.accrued, Interval::singleton(D::from(accrued))?);
        assert_eq!(q.dirty, Interval::singleton(D::from(dirty))?);
        let price = D::from(dirty - accrued);
        let range = D::ZERO..=D::new(42, 2);
        let root = bond.yield_from_schedule_clean_price(&price, &first, &length, range, 20, 8)?;
        assert_eq!(root.stop, RootStop::Exact);
        assert_eq!(root.lower, rate);
    }
    Ok(())
}

#[test]
fn regular_last_period_delegates() -> Test {
    let bond = FixedCouponBond::new(D::from(100), D::from(6), 4)?;
    let half = Q::new(1, 2)?;
    let price = D::new(1195, 1);
    let rate = D::new(3, 2);
    for right in [Cum, Ex] {
        let first = FirstCouponPeriod::new(half.clone(), half.clone(), right)?;
        let old = bond.first_coupon_bounds(&rate, &first, 34)?;
        assert_eq!(bond.schedule_bounds(&rate, &first, &Q::ONE, 34)?, old);
        let rates = D::ZERO..=D::ONE;
        let old = bond.yield_from_first_coupon_clean_price(&price, &first, rates, 20, 8)?;
        let rates = D::ZERO..=D::ONE;
        let new = bond.yield_from_schedule_clean_price(&price, &first, &Q::ONE, rates, 20, 8)?;
        assert_eq!(old, new);
    }
    Ok(())
}

#[test]
fn invalid_lengths_and_zero_coupon_limits() -> Test {
    use ConversionError::{Invalid, NonFinite, Range};
    let current = FirstCouponPeriod::new(Q::ONE, Q::ZERO, Ex)?;
    let last = Q::new(1, 2)?;
    let rate = D::ZERO;
    let single = FixedCouponBond::new(D::ONE, D::ZERO, 1)?;
    let mismatch = single.schedule_bounds(&rate, &current, &last, 12);
    assert_eq!(mismatch, Err(Invalid));
    let rates = D::ZERO..=D::ONE;
    let mismatch = single.yield_from_schedule_clean_price(&D::ONE, &current, &last, rates, 12, 0);
    assert_eq!(mismatch, Err(Invalid));
    let bond = FixedCouponBond::new(D::ONE, D::ZERO, 2)?;
    let fraction = |k: usize| Q::from_ratio(BigInt::from(1), BigUint::from(1u8) << k);
    let edge = fraction(8191)?;
    let q = bond.schedule_bounds(&rate, &current, &edge, 12)?;
    assert_eq!(q.dirty, Interval::singleton(D::ONE)?);
    for (length, error) in [
        (Q::ZERO, Invalid),
        (-Q::ONE, Invalid),
        (Q::new(201, 100)?, Invalid),
        (fraction(8192)?, Range),
    ] {
        let result = bond.schedule_bounds(&rate, &current, &length, 12);
        assert_eq!(result, Err(error));
    }
    for (rate, p, error) in [
        (-D::ONE, 8, Invalid),
        (D::NAN, 8, NonFinite),
        (D::ZERO, 0, Range),
        (D::ZERO, 4097, Range),
    ] {
        let result = bond.schedule_bounds(&rate, &current, &last, p);
        assert_eq!(result, Err(error));
    }
    let rates = D::ZERO..=D::ONE;
    let high = D::from(2);
    let no_root = bond.yield_from_schedule_clean_price(&high, &current, &last, rates, 12, 8);
    assert_eq!(no_root, Err(Invalid));
    Ok(())
}
