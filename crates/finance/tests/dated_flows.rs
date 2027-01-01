//! Dated cash flows against mpmath and exact periodic schedules.

use numkit::{Context, ConversionError, Decimal, RootBracket, RootStop, Rounding, Status};
use numkit_finance::{CivilDate, ContextFinance, DayCount, DecimalFinance};

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Down,
    Rounding::Up,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
];
const GERMAN: DayCount = DayCount::Thirty360EIsda { termination: None };
/// Every convention that accepts arbitrary dates.
const RULES: [DayCount; 7] = [
    DayCount::Actual360,
    DayCount::Actual365Fixed,
    DayCount::ActualActualIsda,
    DayCount::Thirty360,
    DayCount::Thirty360Us,
    DayCount::Thirty360E,
    GERMAN,
];

type Test = Result<(), Box<dyn std::error::Error>>;
type Flows = Vec<(CivilDate, Decimal)>;

fn rule(name: &str) -> Option<DayCount> {
    Some(match name {
        "act360" => DayCount::Actual360,
        "act365" => DayCount::Actual365Fixed,
        "actact" => DayCount::ActualActualIsda,
        "bond" => DayCount::Thirty360,
        "us" => DayCount::Thirty360Us,
        "european" => DayCount::Thirty360E,
        "german" => GERMAN,
        _ => return None,
    })
}

fn schedule(text: &str) -> Result<Flows, Box<dyn std::error::Error>> {
    text.split(',')
        .map(|flow| {
            let (when, amount) = flow.split_once(':').ok_or("missing amount")?;
            let (year, rest) = when.split_once('-').ok_or("missing month")?;
            let (month, day) = rest.split_once('-').ok_or("missing day")?;
            let when = CivilDate::new(year.parse()?, month.parse()?, day.parse()?)?;
            Ok((when, amount.parse()?))
        })
        .collect()
}

fn references(kind: &str) -> impl Iterator<Item = Vec<&'static str>> {
    include_str!("dated_flows.txt")
        .lines()
        .map(|line| line.split(' ').collect::<Vec<_>>())
        .filter(move |fields| fields.first() == Some(&kind))
}

#[test]
fn mpmath_values() -> Test {
    let mut count = 0;
    for fields in references("npv") {
        let [_, basis, rate, flows, value] = fields[..] else {
            panic!("malformed reference {fields:?}");
        };
        let (rate, value): (Decimal, Decimal) = (rate.parse()?, value.parse()?);
        let flows = schedule(flows)?;
        for p in [1, 7, 34, 70] {
            for mode in MODES {
                let mut cx = Context::new(p)?.with_rounding(mode);
                let expected = cx.round(&value);
                let flags = cx.clear_status();
                let got = cx.xnpv(&rate, &flows, rule(basis).unwrap());
                assert!(got.total_cmp(&expected).is_eq(), "{fields:?} {got}");
                assert_eq!(cx.status(), flags);
            }
        }
        count += 1;
    }
    assert_eq!(count, 22);
    Ok(())
}

#[test]
fn mpmath_returns() -> Test {
    let mut count = 0;
    for fields in references("irr") {
        let [_, basis, lower, upper, flows, root] = fields[..] else {
            panic!("malformed reference {fields:?}");
        };
        let root: Decimal = root.parse()?;
        let flows = schedule(flows)?;
        let (lower, upper): (Decimal, Decimal) = (lower.parse()?, upper.parse()?);
        for n in [0, 1, 12, 120] {
            let r = Decimal::xirr(
                &flows,
                rule(basis).unwrap(),
                lower.clone(),
                upper.clone(),
                n,
            )?;
            assert_eq!((r.iterations, r.stop), (n, RootStop::Limit));
            assert!(r.lower < root && root < r.upper, "{fields:?} {r:?}");
        }
        count += 1;
    }
    assert_eq!(count, 8);
    Ok(())
}

/// Payments on the same day each year are whole years apart.
#[test]
fn whole_years_match_npv() -> Test {
    let amounts =
        ["-1000.00", "175", "-3e2", "0", "1.5e3", "142.7"].map(|x| x.parse::<Decimal>().unwrap());
    for basis in &RULES[3..] {
        let flows: Flows = (2019..)
            .map(|y| CivilDate::new(y, 3, 31).unwrap())
            .zip(amounts.clone())
            .collect();
        for rate in ["0", "-0", "0.21", "0.1", "-0.999999", "1e-100", "9", "0.25"] {
            let rate: Decimal = rate.parse()?;
            for mode in MODES {
                let mut cx = Context::new(9)?.with_rounding(mode);
                let expected = cx.npv(&rate, &amounts);
                let flags = cx.clear_status();
                let got = cx.xnpv(&rate, &flows, *basis);
                assert!(got.total_cmp(&expected).is_eq(), "{rate} {got} {expected}");
                assert_eq!(cx.status(), flags, "{rate} {mode:?}");
            }
        }
    }
    // Actual/365 gives whole years between leap days.
    let flows = [
        (CivilDate::new(2021, 1, 1)?, Decimal::from(-100)),
        (CivilDate::new(2022, 1, 1)?, Decimal::from(55)),
        (CivilDate::new(2023, 1, 1)?, Decimal::from(66)),
    ];
    let mut exact = Context::UNLIMITED;
    let half = Decimal::new(25, 2);
    assert_eq!(
        exact.xnpv(&half, &flows, DayCount::Actual365Fixed),
        "-13.76".parse()?
    );
    assert!(exact.status().is_empty());
    Ok(())
}

/// A perfect power can cancel the year fraction's denominator.
#[test]
fn rational_powers_stay_exact() -> Test {
    let quarter = [
        (CivilDate::new(2024, 1, 15)?, Decimal::ZERO),
        (CivilDate::new(2024, 4, 15)?, Decimal::from(11)),
        (CivilDate::new(2024, 7, 15)?, Decimal::from(121)),
    ];
    // 1.4641 = 1.1^4.
    let rate: Decimal = "0.4641".parse()?;
    let mut cx = Context::UNLIMITED;
    assert_eq!(
        cx.xnpv(&rate, &quarter, DayCount::Thirty360E),
        Decimal::from(110)
    );
    assert!(cx.status().is_empty());
    let mut cx = Context::new(2)?;
    assert_eq!(
        cx.xnpv(&rate, &quarter, DayCount::Thirty360E).to_string(),
        "1.1E+2"
    );
    assert_eq!(cx.status() & Status::INEXACT, Status::EMPTY);

    // A tie at p digits, visible only through the exact quotient.
    let tie = [
        (CivilDate::new(2024, 1, 15)?, Decimal::from(1)),
        (CivilDate::new(2024, 4, 15)?, "0.55".parse()?),
    ];
    for (mode, expected) in [(Rounding::HalfEven, "2"), (Rounding::HalfDown, "1")] {
        let mut cx = Context::new(1)?.with_rounding(mode);
        assert_eq!(
            cx.xnpv(&rate, &tie, DayCount::Thirty360E).to_string(),
            expected
        );
        assert!(cx.status().contains(Status::INEXACT));
    }

    // Irrational terms can also cancel, leaving an exact amount.
    let cancel = [
        (CivilDate::new(2024, 1, 15)?, "2.5".parse()?),
        (CivilDate::new(2024, 7, 15)?, Decimal::from(-10)),
        (CivilDate::new(2025, 7, 15)?, Decimal::from(12)),
    ];
    let rate = Decimal::new(2, 1);
    for basis in &RULES[3..] {
        let mut cx = Context::UNLIMITED;
        assert_eq!(cx.xnpv(&rate, &cancel, *basis), "2.5".parse()?);
        let mut cx = Context::new(1)?;
        assert_eq!(cx.xnpv(&rate, &cancel, *basis), Decimal::from(2));
        // Without cancellation the sum is irrational.
        let mut cx = Context::UNLIMITED;
        assert!(cx.xnpv(&rate, &cancel[..2], *basis).is_nan());
        assert_eq!(cx.status(), Status::INVALID_OPERATION);
    }
    Ok(())
}

#[test]
fn exact_returns() -> Test {
    // Half a year at 21% grows by exactly 10%.
    let flows = [
        (CivilDate::new(2024, 1, 31)?, Decimal::from(-100)),
        (CivilDate::new(2024, 7, 31)?, Decimal::from(110)),
    ];
    let r = Decimal::xirr(
        &flows,
        DayCount::Thirty360,
        Decimal::new(11, 2),
        Decimal::new(31, 2),
        5,
    )?;
    let root = Decimal::new(21, 2);
    let expected = RootBracket {
        lower: root.clone(),
        upper: root.clone(),
        iterations: 1,
        stop: RootStop::Exact,
    };
    assert_eq!(r, expected);
    for (lower, upper) in [(root.clone(), Decimal::ONE), (Decimal::ZERO, root.clone())] {
        let r = Decimal::xirr(&flows, DayCount::Thirty360E, lower, upper, 5)?;
        assert_eq!(
            (r.lower, r.iterations, r.stop),
            (root.clone(), 0, RootStop::Exact)
        );
    }
    // A zero return passes through q = 1.
    let even = [
        (CivilDate::new(2023, 5, 17)?, Decimal::from(-7)),
        (CivilDate::new(2024, 1, 2)?, Decimal::from(3)),
        (CivilDate::new(2024, 2, 29)?, Decimal::from(4)),
    ];
    for basis in RULES {
        let r = Decimal::xirr(&even, basis, Decimal::new(-5, 1), Decimal::new(5, 1), 3)?;
        assert_eq!((r.lower, r.stop), (Decimal::ZERO, RootStop::Exact));
        assert_eq!(r.iterations, 1);
    }
    Ok(())
}

#[test]
fn whole_years_match_irr() -> Test {
    let amounts = [-100, 230, -132].map(Decimal::from);
    let flows: Flows = [2021, 2022, 2023]
        .map(|y| CivilDate::new(y, 1, 1).unwrap())
        .into_iter()
        .zip(amounts.clone())
        .collect();
    let cent = |r| Decimal::new(r, 2);
    for basis in [DayCount::Actual365Fixed, DayCount::ActualActualIsda, GERMAN] {
        for (a, b) in [(0, 15), (15, 30), (10, 30), (1, 19)] {
            for n in [0, 1, 40] {
                let expected = Decimal::irr(&amounts, cent(a), cent(b), n)?;
                assert_eq!(Decimal::xirr(&flows, basis, cent(a), cent(b), n)?, expected);
            }
        }
        // Two returns lie inside, so the endpoint signs agree.
        assert_eq!(
            Decimal::xirr(&flows, basis, cent(0), cent(30), 5),
            Err(ConversionError::Invalid)
        );
    }
    Ok(())
}

#[test]
fn equal_dates_need_no_rate() -> Test {
    let today = CivilDate::new(2024, 2, 29)?;
    let flows = [(today, "12.5".parse()?), (today, Decimal::from(-1))];
    let huge: Decimal = "1e10000000000".parse()?;
    for basis in RULES {
        let mut cx = Context::new(3)?;
        assert_eq!(cx.xnpv(&huge, &flows, basis), "11.5".parse()?);
        assert_eq!(cx.xnpv(&huge, &flows[..1], basis), "12.5".parse()?);
        assert!(cx.status().is_empty());
        assert!(cx.xnpv(&-Decimal::ONE, &flows, basis).is_nan());
        assert_eq!(cx.status(), Status::INVALID_OPERATION);
        assert_eq!(
            Decimal::xirr(&flows, basis, Decimal::ZERO, Decimal::ONE, 9),
            Err(ConversionError::Invalid)
        );
    }
    Ok(())
}

#[test]
fn tiny_rate_resolves_past_old_working_digit_cap() -> Test {
    let flows = [
        (CivilDate::new(2024, 1, 1)?, -Decimal::ONE),
        (CivilDate::new(2024, 3, 1)?, Decimal::ONE),
    ];
    let act = DayCount::Actual360;
    // The first midpoint is within 1e-20000 of the return at zero.
    let tiny: Decimal = "1e-20000".parse()?;
    let lower = Decimal::new(-5, 1);
    let mut exact = Context::UNLIMITED;
    let upper = exact.add(&Decimal::new(5, 1), &(&tiny + &tiny));
    let r = Decimal::xirr(&flows, act, lower, upper, 9)?;
    assert_eq!((r.stop, r.iterations), (RootStop::Limit, 9));
    assert!(r.lower < Decimal::ZERO && Decimal::ZERO < r.upper);
    assert!(r.upper <= tiny);
    // Both endpoints now resolve to negative NPV, so the bracket is unbracketed.
    assert_eq!(
        Decimal::xirr(&flows, act, tiny.clone(), Decimal::ONE, 9),
        Err(ConversionError::Invalid)
    );
    // NPV = -1 + (1 + 1e-20000)^(-1/6) = -(1/6)*1e-20000 + O(1e-40000).
    let mut cx = Context::new(5)?;
    assert_eq!(cx.xnpv(&tiny, &flows, act).to_string(), "-1.6667E-20001");
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn errors_limits_and_traps() -> Test {
    let act = DayCount::Actual365Fixed;
    let flows = [
        (CivilDate::new(2024, 1, 1)?, -Decimal::ONE),
        (CivilDate::new(2024, 3, 1)?, Decimal::ONE),
    ];
    let mut cx = Context::new(3)?;
    for rate in [-Decimal::ONE, Decimal::from(-2), Decimal::INFINITY] {
        assert!(cx.xnpv(&rate, &flows, act).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        assert!(Decimal::xirr(&flows, act, rate, Decimal::ONE, 1).is_err());
    }
    assert!(cx.xnpv(&Decimal::ZERO, &[], act).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    let infinite = [(CivilDate::new(2024, 1, 1)?, Decimal::INFINITY)];
    assert!(cx.xnpv(&Decimal::ZERO, &infinite, act).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    let signaling = [(CivilDate::new(2024, 1, 1)?, "sNaN12".parse()?)];
    assert_eq!(cx.xnpv(&Decimal::NAN, &signaling, act).to_string(), "NaN12");
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);

    // Dates outside the coupon period have no ICMA year fraction.
    let icma = DayCount::ActualActualIcma {
        start: CivilDate::new(2024, 1, 1)?,
        end: CivilDate::new(2024, 2, 1)?,
        frequency: 12,
    };
    assert!(cx.xnpv(&Decimal::ZERO, &flows, icma).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    assert_eq!(
        Decimal::xirr(&flows, icma, Decimal::ZERO, Decimal::ONE, 1),
        Err(ConversionError::Range)
    );

    #[cfg(target_pointer_width = "64")]
    {
        let mut max_cx = Context::new(Context::MAX_PRECISION)?;
        assert!(max_cx.xnpv(&Decimal::new(1, 1), &flows, act).is_nan());
        assert_eq!(max_cx.status(), Status::INSUFFICIENT_STORAGE);
    }
    for bad in [&flows[..0], &flows[..1]] {
        assert_eq!(
            Decimal::xirr(bad, act, Decimal::ZERO, Decimal::ONE, 1),
            Err(ConversionError::Invalid)
        );
    }
    let zeros = [flows[0].0, flows[1].0].map(|d| (d, Decimal::ZERO));
    assert_eq!(
        Decimal::xirr(&zeros, act, Decimal::ZERO, Decimal::ONE, 1),
        Err(ConversionError::Invalid)
    );
    assert!(cx.xnpv(&Decimal::ONE, &zeros, act).is_zero());
    assert_eq!(
        Decimal::xirr(&flows, act, Decimal::ONE, Decimal::ZERO, 1),
        Err(ConversionError::Invalid)
    );
    Ok(())
}

#[test]
fn tiny_rate_is_an_exact_endpoint() -> Test {
    let rate = Decimal::new(1, 99_999);
    let flows = [
        (CivilDate::new(2021, 1, 1)?, -Decimal::ONE),
        (CivilDate::new(2022, 1, 1)?, &Decimal::ONE + &rate),
    ];
    let root = Decimal::xirr(
        &flows,
        DayCount::Actual365Fixed,
        rate.clone(),
        Decimal::ONE,
        1,
    )?;
    assert_eq!(root.stop, RootStop::Exact);
    assert_eq!(root.lower, rate);
    assert_eq!(root.upper, rate);
    assert_eq!(root.iterations, 0);
    Ok(())
}

#[test]
fn skipped_years_need_zero_payments_in_periodic_npv() -> Test {
    let flows = [
        (CivilDate::new(2021, 1, 1)?, Decimal::ZERO),
        (CivilDate::new(2023, 1, 1)?, Decimal::from(4)),
    ];
    let mut cx = Context::new(10)?;
    let dated = cx.xnpv(&Decimal::ONE, &flows, DayCount::Actual365Fixed);
    assert_eq!(dated, Decimal::ONE);
    assert_eq!(
        dated,
        cx.npv(
            &Decimal::ONE,
            &[Decimal::ZERO, Decimal::ZERO, Decimal::from(4)]
        )
    );
    Ok(())
}

/// Precision past the old 10,000-digit cap works for both rational and
/// irrational schedules, matching independent high-precision references.
#[test]
fn xnpv_past_10000_digits() -> Test {
    let p = 10_001;
    // Exact rational case: q = 1.21 = 1.1^2, NPV = -100 + 55/1.1 + 55/1.21 = -50/11.
    let rational = [
        (CivilDate::new(2024, 1, 15)?, Decimal::from(-100)),
        (CivilDate::new(2024, 7, 15)?, Decimal::from(55)),
        (CivilDate::new(2025, 1, 15)?, Decimal::from(55)),
    ];
    let mut cx = Context::new(p)?;
    let expected = cx.div(&Decimal::from(-50), &Decimal::from(11));
    let flags = cx.clear_status();
    let got = cx.xnpv(&Decimal::new(21, 2), &rational, DayCount::Thirty360);
    assert!(got.total_cmp(&expected).is_eq());
    assert_eq!(cx.status(), flags);

    // Irrational case: q = 1 + 1e-100, t = 1/2, NPV = -100 + 110 / sqrt(q).
    let irrational = [
        (CivilDate::new(2024, 1, 15)?, Decimal::from(-100)),
        (CivilDate::new(2024, 7, 15)?, Decimal::from(110)),
    ];
    let rate = Decimal::new(1, 100);
    let mut exact = Context::UNLIMITED;
    let q = exact.add(&Decimal::ONE, &rate);
    let mut hi = Context::new(p + 50)?;
    let inv_sqrt = hi.recip_nth_root(&q, 2);
    let reference = hi.fma(&Decimal::from(110), &inv_sqrt, &Decimal::from(-100));
    for mode in [Rounding::HalfEven, Rounding::Floor, Rounding::Ceiling] {
        let mut cx = Context::new(p)?.with_rounding(mode);
        let expected = cx.round(&reference);
        let flags = cx.clear_status();
        let got = cx.xnpv(&rate, &irrational, DayCount::Thirty360);
        assert!(got.total_cmp(&expected).is_eq(), "{mode:?}");
        assert_eq!(cx.status(), flags, "{mode:?}");
    }
    Ok(())
}

/// Exact power detection works past the old 100,000-digit cap in exact
/// contexts, retries cleanly for exact midpoints in rounded contexts, and
/// certifies exact roots in xirr.
#[test]
fn exact_powers_past_100000_digits() -> Test {
    let rate = Decimal::new(1, 500);
    let mut exact = Context::UNLIMITED;
    let q = exact.add(&Decimal::ONE, &rate);
    // Compute q^210 (105,001 digits > old 100,000-digit cap) by binary squaring.
    let mut q210 = Decimal::ONE;
    let mut base = q;
    let mut n = 210u32;
    while n > 0 {
        if n & 1 == 1 {
            q210 = exact.mul(&q210, &base);
        }
        n >>= 1;
        if n > 0 {
            base = exact.mul(&base, &base);
        }
    }
    assert!(q210.precision() > 100_000);

    let start = CivilDate::new(2000, 1, 1)?;
    let end = CivilDate::new(2210, 1, 1)?;

    // Exact midpoint: NPV = 1 + (0.5 * q^210) / q^210 = 1.5.
    let half_q210 = exact.mul(&Decimal::new(5, 1), &q210);
    let midpoint = [(start, Decimal::ONE), (end, half_q210)];
    let mut exact_cx = Context::UNLIMITED;
    assert_eq!(
        exact_cx.xnpv(&rate, &midpoint, DayCount::Thirty360),
        "1.5".parse()?
    );
    assert!(exact_cx.status().is_empty());

    for (mode, expected) in [(Rounding::HalfEven, "2"), (Rounding::HalfDown, "1")] {
        let mut cx = Context::new(1)?.with_rounding(mode);
        assert_eq!(
            cx.xnpv(&rate, &midpoint, DayCount::Thirty360).to_string(),
            expected
        );
        assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    }

    // Exact zero in xirr: NPV = -1 + q^210 / q^210 = 0 at rate.
    let zero_flows = [(start, -Decimal::ONE), (end, q210)];
    let root = Decimal::xirr(
        &zero_flows,
        DayCount::Thirty360,
        rate.clone(),
        Decimal::ONE,
        1,
    )?;
    assert_eq!(root.stop, RootStop::Exact);
    assert_eq!(root.lower, rate);
    assert_eq!(root.upper, rate);
    assert_eq!(root.iterations, 0);
    Ok(())
}

/// xirr resolves a fractional-time sign requiring more than 10,000 working
/// digits of cancellation in the enclosure loop.
#[test]
fn xirr_sign_past_10000_digits() -> Test {
    let rate = Decimal::new(1, 200);
    let mut exact = Context::UNLIMITED;
    let q = exact.add(&Decimal::ONE, &rate);
    // Round sqrt(q) up at 10,005 digits so -1 + a / sqrt(q) is positive and < 1e-10004.
    let mut ceil_cx = Context::new(10_005)?;
    let a = ceil_cx.sqrt_round(&q, Rounding::Ceiling);
    let a_sq = exact.mul(&a, &a);
    let exact_root = exact.sub(&a_sq, &Decimal::ONE);
    let flows = [
        (CivilDate::new(2024, 1, 15)?, -Decimal::ONE),
        (CivilDate::new(2024, 7, 15)?, a),
    ];
    // At rate: NPV > 0 (by ~1e-10005). At 0.01: NPV < 0.
    let r = Decimal::xirr(
        &flows,
        DayCount::Thirty360,
        rate.clone(),
        Decimal::new(1, 2),
        2,
    )?;
    assert_eq!((r.stop, r.iterations), (RootStop::Limit, 2));
    assert!(r.lower < exact_root && exact_root < r.upper);
    Ok(())
}
