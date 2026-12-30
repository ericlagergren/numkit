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
    assert!(FixedCouponBond::new(one.clone(), zero.clone(), 10_001).is_ok());
    assert!(FixedCouponBond::new(Decimal::new(1, i32::MIN), one.clone(), 1).is_ok());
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

#[test]
fn large_periods_including_u32_max() -> Test {
    // n = u32::MAX at small yield r = 1e-9 (v^n is ~0.0136, not negligible),
    // checked against Python decimal (120 digits) closed forms.
    let bond = FixedCouponBond::new(Decimal::from(100), Decimal::from(5), u32::MAX)?;
    let r = Decimal::new(1, 9);
    let refs = [
        "4931814912.774015424592794313559856873784744587867406280865824515",
        "940619686.412868446410539966510639477052614890426985604121767007",
        "940619685.472248760938291205572348271480266618946718985175048022",
        "1626202861089042465.850497177715980358335893794227465680040830020",
    ]
    .map(|s| s.parse::<Decimal>().unwrap());
    for mode in [Rounding::Floor, Rounding::Ceiling, Rounding::HalfEven] {
        let mut cx = Context::new(40)?.with_rounding(mode);
        let m = bond.measures(&r, &mut cx)?;
        assert_eq!(m.price, bond.price(&r, &mut cx)?);
        assert_eq!(m.price, cx.round(&refs[0]), "P {mode:?}");
        assert_eq!(m.macaulay_duration, cx.round(&refs[1]), "Mac {mode:?}");
        assert_eq!(m.modified_duration, cx.round(&refs[2]), "Mod {mode:?}");
        assert_eq!(m.convexity, cx.round(&refs[3]), "Con {mode:?}");
    }

    // n = u32::MAX at zero yield (closed-form tri / sum_t_t1).
    let mut cx = Context::new(40)?;
    let m0 = bond.measures(&Decimal::ZERO, &mut cx)?;
    assert_eq!(m0.price, Decimal::from(21_474_836_575u64));
    assert_eq!(
        m0.macaulay_duration,
        "2147483657.999999951105565048985710383689".parse()?
    );
    assert_eq!(m0.modified_duration, m0.macaulay_duration);
    assert_eq!(
        m0.convexity,
        "6148914749934403304.000001238659018759029".parse()?
    );

    // n = u32::MAX at r = 0.05 converges to perpetuity limits (P = 100, Mac < 21, Mod < 20, Conv < 800).
    let par_rate = Decimal::new(5, 2);
    cx.clear_status();
    let mp = bond.measures(&par_rate, &mut cx)?;
    assert_eq!(mp.price, Decimal::from(100));
    assert_eq!(mp.macaulay_duration, Decimal::from(21));
    assert_eq!(mp.modified_duration, Decimal::from(20));
    assert_eq!(mp.convexity, Decimal::from(800));
    assert!(cx.clear_status().contains(Status::INEXACT));
    let mut fl10 = Context::new(10)?.with_rounding(Rounding::Floor);
    let mp_fl = bond.measures(&par_rate, &mut fl10)?;
    assert_eq!(mp_fl.price, Decimal::from(100));
    assert_eq!(mp_fl.macaulay_duration, "20.99999999".parse()?);
    assert_eq!(mp_fl.modified_duration, "19.99999999".parse()?);
    assert_eq!(mp_fl.convexity, "799.9999999".parse()?);
    assert!(fl10.clear_status().contains(Status::INEXACT));

    // Zero coupon at n = u32::MAX and r = 1e-9.
    let zero = FixedCouponBond::new(Decimal::from(100), Decimal::ZERO, u32::MAX)?;
    let mz = zero.measures(&r, &mut cx)?;
    assert_eq!(
        mz.price,
        "1.363701771793726944018652609175914707823".parse()?
    );
    assert_eq!(mz.macaulay_duration, Decimal::from(u32::MAX));
    assert_eq!(
        mz.modified_duration,
        "4294967290.705032709294967290705032709295".parse()?
    );
    assert_eq!(
        mz.convexity,
        "18446744032521096236.51106349445677677458".parse()?
    );

    // Negative yield past 10,000 periods: n = 10,001, r = -0.0001.
    let neg_bond = FixedCouponBond::new(Decimal::from(100), Decimal::from(5), 10_001)?;
    let neg_r = Decimal::new(-1, 4);
    let mn = neg_bond.measures(&neg_r, &mut cx)?;
    assert_eq!(
        mn.price,
        "86206.35016103961214691962111597480914626".parse()?
    );
    assert_eq!(
        mn.macaulay_duration,
        "5834.150610898189946607400644760113220589".parse()?
    );
    assert_eq!(
        mn.modified_duration,
        "5834.734084306620608668267471507263946984".parse()?
    );
    assert_eq!(
        mn.convexity,
        "42015569.64547305779109603975133428764414".parse()?
    );

    // YTM at n = u32::MAX (exact par shortcut and non-par bisection).
    let par_b =
        bond.yield_to_maturity(&Decimal::from(100), Decimal::ZERO, Decimal::new(1, 1), 10)?;
    assert_eq!(
        (par_b.stop, par_b.lower, par_b.upper),
        (RootStop::Exact, par_rate.clone(), par_rate)
    );
    let target = Decimal::from(1000);
    let ytm = bond.yield_to_maturity(&target, Decimal::ZERO, Decimal::new(1, 1), 40)?;
    assert_eq!(ytm.stop, RootStop::Limit);
    let mut check_cx = Context::new(24)?;
    assert!(bond.price(&ytm.lower, &mut check_cx)? >= target);
    assert!(bond.price(&ytm.upper, &mut check_cx)? <= target);
    Ok(())
}

#[test]
fn wide_gaps_and_high_precision() -> Test {
    // Huge exponent gap between face and coupon (both directions), at r = 0 and r = 0.05.
    let huge_face = FixedCouponBond::new(Decimal::new(1, i32::MIN), Decimal::ONE, 10)?;
    let mut fl = Context::new(10)?.with_rounding(Rounding::Floor);
    let mut ce = Context::new(10)?.with_rounding(Rounding::Ceiling);
    let m0_fl = huge_face.measures(&Decimal::ZERO, &mut fl)?;
    assert_eq!(m0_fl.price, Decimal::new(1, i32::MIN));
    assert_eq!(m0_fl.macaulay_duration, "9.999999999".parse()?);
    let m0_ce = huge_face.measures(&Decimal::ZERO, &mut ce)?;
    assert_eq!(m0_ce.macaulay_duration, Decimal::from(10));
    let r = Decimal::new(5, 2);
    let m5 = huge_face.measures(&r, &mut fl)?;
    assert_eq!(m5.macaulay_duration, "9.999999999".parse()?);
    let ytm0 =
        huge_face.yield_to_maturity(&Decimal::new(1, i32::MIN), Decimal::ZERO, Decimal::ONE, 10)?;
    assert!(ytm0.lower >= Decimal::ZERO && ytm0.upper <= Decimal::ONE);

    // Reverse gap: tiny face, huge coupon.
    let huge_coupon =
        FixedCouponBond::new(Decimal::new(1, 1_000_000), Decimal::new(1, -1_000_000), 10)?;
    let mc = huge_coupon.measures(&Decimal::ZERO, &mut fl)?;
    assert_eq!(mc.price, Decimal::new(1, -1_000_001));
    assert_eq!(mc.macaulay_duration, "5.500000000".parse()?);

    // Precision past 4,096 digits: zero-coupon bond, F = 100, r = 2 => P = 100/3.
    let zero = FixedCouponBond::new(Decimal::from(100), Decimal::ZERO, 1)?;
    let mut wide = Context::new(5000)?;
    let p = zero.price(&Decimal::from(2), &mut wide)?;
    assert!(wide.status().contains(Status::INEXACT));
    let s = p.to_string();
    assert_eq!(s.len(), 5001); // "33." + 4998 digits
    assert!(s.starts_with("33.3333333333"));
    assert!(s.ends_with("333333"));

    // Tiny yield past 100,000 digits with wide gap: 110 - 205e-100001 + ...
    let small_r = "1e-100001".parse::<Decimal>()?;
    let mut cx = Context::new(16)?;
    let b = FixedCouponBond::new(Decimal::from(100), Decimal::from(5), 2)?;
    assert_eq!(b.price(&small_r, &mut cx)?, Decimal::from(110));
    assert!(cx.clear_status().contains(Status::INEXACT));
    let mut fl16 = Context::new(16)?.with_rounding(Rounding::Floor);
    assert_eq!(b.price(&small_r, &mut fl16)?, "109.9999999999999".parse()?);
    assert!(fl16.clear_status().contains(Status::INEXACT));
    Ok(())
}

#[test]
fn regression_review_fixes() -> Test {
    // 1. Non-par u32::MAX bonds near exact perpetuity limits (positive and negative E).
    for (face, coupon, r, p_lim, mac_lim, mod_lim, conv_lim, above) in [
        (101, 5, Decimal::new(5, 2), "100", "21", "20", "800", true),
        (100, 5, Decimal::new(1, 1), "50", "11", "10", "200", true),
        (99, 5, Decimal::new(5, 2), "100", "21", "20", "800", false),
    ] {
        let bond = FixedCouponBond::new(Decimal::from(face), Decimal::from(coupon), u32::MAX)?;
        let p_d: Decimal = p_lim.parse()?;
        let mac_d: Decimal = mac_lim.parse()?;
        let mod_d: Decimal = mod_lim.parse()?;
        let conv_d: Decimal = conv_lim.parse()?;
        for mode in [Rounding::HalfEven, Rounding::Floor, Rounding::Ceiling] {
            let mut cx = Context::new(16)?.with_rounding(mode);
            let m = bond.measures(&r, &mut cx)?;
            assert!(cx.clear_status().contains(Status::INEXACT));
            assert_eq!(m.price, bond.price(&r, &mut cx)?);
            let eps = Decimal::new(if above { 1 } else { -1 }, 30);
            let mut ref_cx = Context::new(16)?.with_rounding(mode);
            assert_eq!(m.price, ref_cx.add(&p_d, &eps), "{face} {r} P {mode:?}");
            assert_eq!(
                m.macaulay_duration,
                ref_cx.add(&mac_d, &eps),
                "{face} {r} Mac {mode:?}"
            );
            assert_eq!(
                m.modified_duration,
                ref_cx.add(&mod_d, &eps),
                "{face} {r} Mod {mode:?}"
            );
            assert_eq!(
                m.convexity,
                ref_cx.add(&conv_d, &eps),
                "{face} {r} Conv {mode:?}"
            );
        }
    }
    // price_cmp(0.05, 100) for F = 101, C = 5, n = u32::MAX must see P(0.05) > 100.
    let perp_above = FixedCouponBond::new(Decimal::from(101), Decimal::from(5), u32::MAX)?;
    let b = perp_above.yield_to_maturity(
        &Decimal::from(100),
        Decimal::new(1, 2),
        Decimal::new(9, 2),
        1,
    )?;
    assert_eq!(b.stop, RootStop::Limit);
    assert_eq!((b.lower, b.upper), (Decimal::new(5, 2), Decimal::new(9, 2)));

    // Also ex-coupon settlement on non-par u32::MAX bond at r = 0.05.
    let ex = perp_above.settlement_bounds_with(
        &Decimal::new(5, 2),
        &Rational::ZERO,
        numkit::CouponEntitlement::Ex,
        20,
    )?;
    assert!(ex.dirty.width_with(&mut Context::new(30)?)? < Decimal::new(1, 15));

    // 2. price_cmp lazy exact_q upgrade: rate = 1e-100001, C = 0, F = 1 + 1e-100001, n = 1, target = 1.
    let tiny_r: Decimal = "1e-100001".parse()?;
    let mut exact = Context::UNLIMITED;
    let face = exact.add(&Decimal::ONE, &tiny_r);
    let one_period = FixedCouponBond::new(face, Decimal::ZERO, 1)?;
    let eq_b = one_period.yield_to_maturity(&Decimal::ONE, tiny_r.clone(), Decimal::ONE, 1)?;
    assert_eq!(
        (eq_b.stop, eq_b.lower, eq_b.upper, eq_b.iterations),
        (RootStop::Exact, tiny_r.clone(), tiny_r, 0)
    );

    // 3. periods == 1 with huge face/coupon gap at r = 0 and r = 0.05.
    let big_one = FixedCouponBond::new("1e1000000000".parse()?, Decimal::ONE, 1)?;
    let mut cx10 = Context::new(10)?;
    let m0 = big_one.measures(&Decimal::ZERO, &mut cx10)?;
    assert_eq!(m0.price, "1e1000000000".parse()?);
    assert_eq!(m0.macaulay_duration, Decimal::ONE);
    assert_eq!(m0.modified_duration, Decimal::ONE);
    assert_eq!(m0.convexity, Decimal::from(2));
    assert!(cx10.clear_status().contains(Status::INEXACT));

    let r05 = Decimal::new(5, 2);
    let m5 = big_one.measures(&r05, &mut cx10)?;
    assert_eq!(m5.macaulay_duration, Decimal::ONE);
    assert_eq!(m5.modified_duration, "0.9523809524".parse()?);
    assert_eq!(m5.convexity, "1.814058957".parse()?);
    assert!(cx10.clear_status().contains(Status::INEXACT));

    // 4. Preserve OVERFLOW vs INSUFFICIENT_STORAGE on Err(ConversionError::Range).
    for (bond, rate) in [
        (
            FixedCouponBond::new(Decimal::from(100), Decimal::ZERO, 500)?,
            Decimal::new(1, 2),
        ),
        (
            FixedCouponBond::new(Decimal::from(100), Decimal::new(1, 1_000_000), 1000)?,
            Decimal::ZERO,
        ),
        (
            FixedCouponBond::new(Decimal::from(100), Decimal::ONE, 500)?,
            Decimal::new(1, 2),
        ),
    ] {
        let mut restricted = Context::new(4)?.with_exponents(-2, 2)?;
        restricted.traps = Status::OVERFLOW;
        restricted.raise(Status::DIVISION_BY_ZERO);
        assert_eq!(
            bond.measures(&rate, &mut restricted),
            Err(ConversionError::Range)
        );
        assert_eq!(
            restricted.status(),
            Status::DIVISION_BY_ZERO | Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
        );
        assert_eq!(restricted.check(), Err(Status::OVERFLOW));
    }

    // Genuine INSUFFICIENT_STORAGE without allocating huge buffers or leaking INEXACT/ROUNDED.
    let mut exact_cx = Context::UNLIMITED;
    exact_cx.raise(Status::DIVISION_BY_ZERO);
    let huge_rate: Decimal = "1e100000000000000".parse()?;
    assert_eq!(
        FixedCouponBond::new(Decimal::from(100), Decimal::ONE, 2)?
            .measures(&huge_rate, &mut exact_cx),
        Err(ConversionError::Range)
    );
    assert_eq!(
        exact_cx.status(),
        Status::DIVISION_BY_ZERO | Status::INSUFFICIENT_STORAGE
    );
    Ok(())
}
