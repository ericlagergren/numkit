//! Interior references, endpoints and small tails of positive distributions.
#![cfg(feature = "special")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn mpmath_values() -> Test {
    let mut count = 0;
    for line in include_str!("closed_distributions.txt").lines() {
        let mut fields = line.split_whitespace();
        let op = fields.next().unwrap();
        let x: Decimal = fields.next().unwrap().parse()?;
        let a: Decimal = fields.next().unwrap().parse()?;
        let b: Decimal = fields.next().unwrap().parse()?;
        let want: Decimal = fields.next().unwrap().parse()?;
        assert!(fields.next().is_none());
        // Only use directed references where the fixture retains
        // distinguishing digits beyond the requested precision.
        let modes = [
            Rounding::HalfUp,
            Rounding::HalfDown,
            Rounding::HalfFloor,
            Rounding::HalfCeiling,
            Rounding::Down,
            Rounding::Up,
            Rounding::Floor,
            Rounding::Ceiling,
            Rounding::ZeroFiveUp,
        ];
        let extra = modes
            .into_iter()
            .filter(|_| want.precision() > 55)
            .map(|m| (34, m));
        for (digits, mode) in [16, 34, 68]
            .map(|p| (p, Rounding::HalfEven))
            .into_iter()
            .chain(extra)
        {
            let mut cx = Context::new(digits)?.with_rounding(mode);
            let got = match op {
                "lognormal_pdf" => cx.lognormal_pdf(&x, &a, &b),
                "lognormal_cdf" => cx.lognormal_cdf(&x, &a, &b),
                "lognormal_sf" => cx.lognormal_sf(&x, &a, &b),
                "lognormal_inv" => cx.lognormal_inv(&x, &a, &b),
                "lognormal_isf" => cx.lognormal_isf(&x, &a, &b),
                "weibull_pdf" => cx.weibull_pdf(&x, &a, &b),
                "weibull_cdf" => cx.weibull_cdf(&x, &a, &b),
                "weibull_sf" => cx.weibull_sf(&x, &a, &b),
                "weibull_inv" => cx.weibull_inv(&x, &a, &b),
                "weibull_isf" => cx.weibull_isf(&x, &a, &b),
                _ => panic!("unknown method"),
            };
            let expected = Context::new(digits)?.with_rounding(mode).round(&want);
            assert_eq!(
                got,
                expected,
                "{op}({x}, {a}, {b}), precision {digits}, {mode:?}, flags {:?}",
                cx.status()
            );
        }
        count += 1;
    }
    assert_eq!(count, 51);
    Ok(())
}

#[test]
fn support_and_limits() -> Test {
    let (zero, one, two) = (Decimal::ZERO, Decimal::ONE, Decimal::from(2));
    let half = Decimal::new(5, 1);
    for mut cx in [Context::UNLIMITED, Context::new(961)?] {
        for x in [-&zero, zero.clone(), -&one, Decimal::NEG_INFINITY] {
            assert_eq!(cx.lognormal_pdf(&x, &zero, &one), zero);
            assert_eq!(cx.lognormal_cdf(&x, &zero, &one), zero);
            assert_eq!(cx.lognormal_sf(&x, &zero, &one), one);
            assert_eq!(cx.weibull_pdf(&x, &two, &one), zero);
            assert_eq!(cx.weibull_cdf(&x, &one, &one), zero);
            assert_eq!(cx.weibull_sf(&x, &one, &one), one);
        }
        assert_eq!(cx.weibull_pdf(&zero, &one, &two), half);
        assert_eq!(cx.lognormal_inv(&half, &zero, &two), one);
        assert_eq!(cx.lognormal_cdf(&one, &zero, &two), half);
        assert_eq!(cx.lognormal_sf(&one, &zero, &two), half);
        assert_eq!(cx.lognormal_cdf(&Decimal::INFINITY, &zero, &one), one);
        assert_eq!(cx.weibull_sf(&Decimal::INFINITY, &two, &one), zero);
        assert_eq!(cx.lognormal_inv(&zero, &zero, &one), zero);
        assert_eq!(cx.weibull_isf(&one, &two, &one), zero);
        assert_eq!(cx.status(), Status::EMPTY);
        assert_eq!(cx.weibull_pdf(&zero, &half, &one), Decimal::INFINITY);
        assert_eq!(cx.lognormal_inv(&one, &zero, &one), Decimal::INFINITY);
        assert_eq!(cx.weibull_isf(&zero, &one, &one), Decimal::INFINITY);
        assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
        let peak = cx.lognormal_pdf(&one, &zero, &one);
        let median = cx.weibull_inv(&half, &two, &one);
        if numkit::FloatContext::is_unlimited(&cx) {
            assert!(peak.is_nan() && median.is_nan());
            assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        } else {
            assert!(peak > Decimal::new(39, 2) && peak < Decimal::new(40, 2));
            assert!(median > Decimal::new(83, 2) && median < Decimal::new(84, 2));
            assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    Ok(())
}

#[test]
fn invalid_and_special() {
    let mut cx = Context::DEFAULT;
    let (zero, one) = (Decimal::ZERO, Decimal::ONE);
    for invalid in [
        zero.clone(),
        -&one,
        Decimal::INFINITY,
        Decimal::NEG_INFINITY,
    ] {
        assert!(cx.lognormal_cdf(&zero, &one, &invalid).is_nan());
        assert!(cx.weibull_sf(&zero, &invalid, &one).is_nan());
        assert!(cx.weibull_pdf(&one, &one, &invalid).is_nan());
    }
    assert!(cx.lognormal_pdf(&zero, &Decimal::INFINITY, &one).is_nan());
    for p in [-&one, Decimal::from(2), Decimal::INFINITY] {
        assert!(cx.lognormal_isf(&p, &zero, &one).is_nan());
        assert!(cx.weibull_inv(&p, &one, &one).is_nan());
    }
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    assert!(cx.lognormal_inv(&Decimal::NAN, &zero, &one).is_nan());
    assert_eq!(cx.status(), Status::EMPTY);
    assert!(cx.weibull_pdf(&one, &Decimal::SNAN, &one).is_nan());
    assert_eq!(cx.status(), Status::INVALID_OPERATION);
}

#[test]
fn round_trip_each_tail() -> Test {
    let mut cx = Context::new(48)?;
    let mut compare = Context::new(38)?;
    let a = Decimal::new(125, 2);
    let b = Decimal::new(75, 2);
    for p in ["1e-200", "1e-80", "0.001", "0.25", "0.5", "0.875"] {
        let p: Decimal = p.parse()?;
        let q = cx.lognormal_inv(&p, &a, &b);
        assert_eq!(compare.round(&cx.lognormal_cdf(&q, &a, &b)), p);
        let q = cx.lognormal_isf(&p, &a, &b);
        assert_eq!(compare.round(&cx.lognormal_sf(&q, &a, &b)), p);
        let q = cx.weibull_inv(&p, &a, &b);
        assert_eq!(compare.round(&cx.weibull_cdf(&q, &a, &b)), p);
        let q = cx.weibull_isf(&p, &a, &b);
        assert_eq!(compare.round(&cx.weibull_sf(&q, &a, &b)), p);
    }
    Ok(())
}

#[test]
fn directed_limits_and_sticky_flags() -> Test {
    let mut cx = Context::new(8)?
        .with_exponents(-15, 15)?
        .with_rounding(Rounding::Floor);
    cx.raise(Status::DIVISION_BY_ZERO);
    let one = Decimal::ONE;
    let two = Decimal::from(2);
    let large = Decimal::from(100);
    let below_one = Decimal::new(99999999, 8);
    assert_eq!(cx.weibull_cdf(&large, &two, &one), below_one);
    let tiny = Decimal::new(1, 100);
    assert_eq!(cx.weibull_sf(&tiny, &two, &one), below_one);
    assert_eq!(
        cx.clear_status(),
        Status::DIVISION_BY_ZERO | Status::INEXACT | Status::ROUNDED
    );
    cx.rounding = Rounding::Ceiling;
    assert_eq!(cx.weibull_sf(&large, &two, &one), Decimal::new(1, 22));
    assert!(
        cx.clear_status()
            .contains(Status::SUBNORMAL | Status::UNDERFLOW | Status::INEXACT)
    );
    assert_eq!(
        cx.lognormal_cdf(&tiny, &Decimal::ZERO, &one),
        Decimal::new(1, 22)
    );
    assert!(cx.status().contains(Status::UNDERFLOW));
    assert_eq!(cx.rounding, Rounding::Ceiling);
    Ok(())
}

#[test]
fn monotone_and_high_precision() -> Test {
    let mut cx = Context::new(24)?;
    let one = Decimal::ONE;
    let mut previous = (Decimal::ZERO, Decimal::ONE, Decimal::ZERO, Decimal::ONE);
    for n in 1..=20 {
        let x = Decimal::new(n, 1);
        let probabilities = (
            cx.lognormal_cdf(&x, &one, &one),
            cx.lognormal_sf(&x, &one, &one),
            cx.weibull_cdf(&x, &one, &one),
            cx.weibull_sf(&x, &one, &one),
        );
        assert!(probabilities.0 > previous.0 && probabilities.1 < previous.1);
        assert!(probabilities.2 > previous.2 && probabilities.3 < previous.3);
        previous = probabilities;
    }
    let mut wide = Context::new(960)?;
    let peak = wide.lognormal_pdf(&one, &Decimal::ZERO, &one);
    assert_eq!(peak.precision(), 960);
    assert_eq!(cx.round(&peak), cx.normal_pdf(&Decimal::ZERO));
    Ok(())
}

#[test]
fn tiny_exponential_limits_retain_direction() -> Test {
    let p = Decimal::new(1, 200);
    let one = Decimal::ONE;
    let mut cx = Context::new(8)?.with_rounding(Rounding::Ceiling);
    assert_eq!(cx.weibull_inv(&p, &one, &one), cx.next_plus(&p));
    cx.rounding = Rounding::Floor;
    assert_eq!(cx.weibull_cdf(&p, &one, &one), cx.next_minus(&p));
    assert_eq!(cx.weibull_sf(&p, &one, &one), cx.next_minus(&one));
    Ok(())
}

#[test]
fn tiny_weibull_integer_powers_retain_direction() -> Test {
    let x = Decimal::new(1, 200);
    let k = Decimal::from(6);
    let scale = Decimal::ONE;
    let hazard = Decimal::new(1, 1200);
    let mut cx = Context::new(8)?.with_rounding(Rounding::Floor);
    assert_eq!(cx.weibull_cdf(&x, &k, &scale), cx.next_minus(&hazard));
    assert_eq!(
        cx.weibull_pdf(&x, &k, &scale),
        cx.next_minus(&Decimal::new(6, 1000))
    );
    assert_eq!(
        cx.weibull_pdf(&x, &scale, &Decimal::from(4)),
        cx.next_minus(&Decimal::new(25, 2))
    );
    cx.rounding = Rounding::Ceiling;
    assert_eq!(cx.weibull_inv(&hazard, &k, &scale), cx.next_plus(&x));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}
