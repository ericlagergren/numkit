//! Discount each irregular first payment independently of the regular tail.
#![cfg(feature = "alloc")]

use numkit::{
    BigInt, BigUint, Context, ConversionError,
    CouponEntitlement::{Cum, Ex},
    Decimal as D, FirstCouponPeriod, FixedCouponBond, Interval, Rational as Q, RootStop,
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn exact_short_and_long_schedules() -> Test {
    let mut guard = Context::new(80)?;
    let mut count = 0;
    for (a, b) in [(1u32, 2u32), (2, 3), (3, 2), (5, 4), (2, 1)] {
        let length = Q::new(a.into(), b.into())?;
        for (n, d) in [(0u32, 1u32), (1, 2), (2, 3)] {
            let elapsed = Q::new(n.into(), d.into())?;
            // q = (r/10)^(bd), T = a(d−n)/(bd). The discount for
            // payment k is (10/r)^(a(d−n) + bd(k−1)).
            let h = b * d;
            let cum = FirstCouponPeriod::new(length.clone(), elapsed.clone(), Cum)?;
            let ex = FirstCouponPeriod::new(length.clone(), elapsed.clone(), Ex)?;
            for r in [9i128, 10, 11] {
                let rate = D::new(r.pow(h) - 10i128.pow(h), h as i32);
                let step = Q::new(10, r as u128)?;
                for periods in [1, 3] {
                    for cash in [0i128, 6] {
                        let bond = FixedCouponBond::new(D::from(100), D::from(cash), periods)?;
                        let coupon = Q::from_integer(cash);
                        let first = &coupon * &length;
                        for (right, stub) in [(Cum, &cum), (Ex, &ex)] {
                            let quote = bond.first_coupon_bounds(&rate, stub, 38)?;
                            let mut dirty = Q::ZERO;
                            for k in 1..=periods {
                                let mut pv = if k > 1 {
                                    coupon.clone()
                                } else if right == Cum {
                                    first.clone()
                                } else {
                                    Q::ZERO
                                };
                                if k == periods {
                                    pv += Q::from_integer(100);
                                }
                                for _ in 0..a * (d - n) + h * (k - 1) {
                                    pv *= &step;
                                }
                                dirty += pv;
                            }
                            let mut accrued = &first * &elapsed;
                            if right == Ex {
                                accrued -= &first;
                            }
                            let clean = &dirty - &accrued;
                            for (range, value) in [
                                (quote.dirty, dirty),
                                (quote.accrued, accrued),
                                (quote.clean, clean),
                            ] {
                                let target = Interval::from_rational(&value, &mut guard)?;
                                assert!(range.encloses(target));
                                assert!(range.width_with(&mut guard)? < D::new(1, 22));
                            }
                            count += 1;
                        }
                    }
                }
            }
        }
    }
    assert_eq!(count, 360);
    Ok(())
}

#[test]
fn exact_regular_delegation() -> Test {
    let bond = FixedCouponBond::new(D::from(100), D::from(6), 4)?;
    let elapsed = Q::new(1, 2)?;
    let rate = D::new(5, 2);
    let price = D::from(121);
    for right in [Cum, Ex] {
        let regular = FirstCouponPeriod::new(Q::ONE, elapsed.clone(), right)?;
        let legacy = bond.settlement_bounds_with(&rate, &elapsed, right, 30)?;
        assert_eq!(bond.first_coupon_bounds(&rate, &regular, 30)?, legacy);
        let range = D::ZERO..=D::ONE;
        let old = bond.yield_from_clean_price_with(&price, &elapsed, right, range, 20, 10)?;
        let range = D::ZERO..=D::ONE;
        let new = bond.yield_from_first_coupon_clean_price(&price, &regular, range, 20, 10)?;
        assert_eq!(new, old);
    }
    Ok(())
}

#[test]
fn recover_yields_and_retain_last_principal() -> Test {
    for (a, right, face, price) in [
        (1, Cum, 118, 110),
        (1, Ex, 121, 113),
        (3, Cum, 1322, 1000),
        (3, Ex, 1331, 1009),
    ] {
        let bond = FixedCouponBond::new(D::from(face), D::from(6), 1)?;
        let stub = FirstCouponPeriod::new(Q::new(a, 2)?, Q::ZERO, right)?;
        let price = D::from(price);
        let rates = D::ZERO..=D::new(42, 2);
        let root = bond.yield_from_first_coupon_clean_price(&price, &stub, rates, 20, 8)?;
        assert_eq!(root.stop, RootStop::Exact);
        assert_eq!(root.iterations, 1);
        assert_eq!(root.lower, D::new(21, 2));
        assert_eq!(root.upper, root.lower);
        let rates = D::ZERO..=D::ONE;
        let b = bond.yield_from_first_coupon_clean_price(&price, &stub, rates, 20, 24)?;
        assert_eq!(b.stop, RootStop::Limit);
        assert!(b.lower < root.lower && b.upper > root.upper);
    }
    Ok(())
}

#[test]
fn tiny_time_and_yield_near_minus_one() -> Test {
    let half = Q::new(1, 2)?;
    let short = FirstCouponPeriod::new(half.clone(), Q::ZERO, Ex)?;
    let zero = FixedCouponBond::new(D::from(100), D::ZERO, 1)?;
    let near = D::new(-999_999_999_999_999_999, 18);
    let q = zero.first_coupon_bounds(&near, &short, 20)?;
    assert_eq!(q.dirty, Interval::singleton(D::new(1, -11))?);
    assert_eq!(q.dirty, q.clean);
    let almost = Q::ONE - Q::new(1, 10u128.pow(30))?;
    let stub = FirstCouponPeriod::new(half, almost, Ex)?;
    let coupon = FixedCouponBond::new(D::from(100), D::from(6), 1)?;
    let q = coupon.first_coupon_bounds(&D::ZERO, &stub, 12)?;
    assert_eq!(q.accrued, Interval::singleton(D::new(-3, 30))?);
    let price = D::from(100);
    let low = zero.yield_from_first_coupon_clean_price(&price, &stub, near..=D::ONE, 12, 8);
    assert_eq!(low, Err(ConversionError::Inexact));
    let rates = D::new(-5, 1)..=D::new(5, 1);
    let high = zero.yield_from_first_coupon_clean_price(&price, &stub, rates, 80, 8)?;
    assert_eq!(high.stop, RootStop::Exact);
    assert_eq!(high.lower, D::ZERO);
    Ok(())
}

#[test]
fn period_and_solver_limits() -> Test {
    use ConversionError::{Invalid, NonFinite, Range};
    for (length, elapsed) in [
        (Q::ZERO, Q::ZERO),
        (-Q::ONE, Q::ZERO),
        (Q::new(201, 100)?, Q::ZERO),
        (Q::ONE, -Q::ONE),
        (Q::ONE, Q::ONE),
    ] {
        assert_eq!(FirstCouponPeriod::new(length, elapsed, Cum), Err(Invalid));
    }
    let fraction = |k: usize| Q::from_ratio(BigInt::from(1), BigUint::from(1u8) << k);
    let tiny = fraction(10_000)?;
    let edge = FirstCouponPeriod::new(tiny.clone(), Q::ONE - tiny.clone(), Ex)?;
    let bond = FixedCouponBond::new(D::ONE, D::ONE, 1)?;
    let quote = bond.first_coupon_bounds(&D::ZERO, &edge, 8)?;
    assert!(quote.accrued.as_bounds().1 < &D::ZERO);
    let nz = bond.first_coupon_bounds(&D::new(5, 2), &edge, 16)?;
    assert!(nz.dirty.encloses(Interval::singleton(D::ONE)?));
    assert!(nz.dirty.width_with(&mut Context::new(20)?)? < D::new(1, 13));
    let period = FirstCouponPeriod::new(Q::from_integer(2), Q::ZERO, Cum)?;
    for (rate, p, error) in [
        (-D::ONE, 8, Invalid),
        (D::NAN, 8, NonFinite),
        (D::ZERO, 0, Range),
    ] {
        assert_eq!(bond.first_coupon_bounds(&rate, &period, p), Err(error));
    }
    // Precision past 4,096 digits: F = 1, C = 1, L = 2, f = 0, Cum, r = 2 => (1 + 2) / 3^2 = 1/3.
    let wide = bond.first_coupon_bounds(&D::from(2), &period, 4097)?;
    let mut check = Context::new(4100)?;
    assert!(
        wide.dirty
            .encloses(Interval::from_rational(&Q::new(1, 3)?, &mut check)?)
    );
    assert!(wide.dirty.width_with(&mut check)? < D::new(1, 4090));

    // Periods past 10,000 compared against Python decimal closed form.
    let long_bond = FixedCouponBond::new(D::from(100), D::from(5), 10_001)?;
    let stub = FirstCouponPeriod::new(Q::new(1, 2)?, Q::new(1, 3)?, Cum)?;
    let quote = long_bond.first_coupon_bounds(&D::new(5, 2), &stub, 30)?;
    assert!(
        Interval::new(
            "100.84648504763519230764".parse()?,
            "100.84648504763519230765".parse()?,
        )?
        .encloses(quote.dirty)
    );
    assert!(
        Interval::new(
            "100.01315171430185897431".parse()?,
            "100.01315171430185897432".parse()?,
        )?
        .encloses(quote.clean)
    );

    // Also test periods = u32::MAX with short first coupon.
    let max_bond = FixedCouponBond::new(D::from(100), D::from(5), u32::MAX)?;
    let q_max = max_bond.first_coupon_bounds(&D::new(5, 2), &stub, 30)?;
    assert!(
        Interval::new(
            "100.84648504763519230764".parse()?,
            "100.84648504763519230765".parse()?,
        )?
        .encloses(q_max.dirty)
    );

    let rates = D::ZERO..=D::ONE;
    let invalid = bond.yield_from_first_coupon_clean_price(&D::from(4), &period, rates, 8, 2);
    assert_eq!(invalid, Err(Invalid));
    Ok(())
}
