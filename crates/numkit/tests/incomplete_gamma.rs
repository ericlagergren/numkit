//! Regularized incomplete gamma against directed MPFR and independent tails.
#![cfg(test)]
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

fn decimal(s: &str) -> Decimal {
    s.parse().unwrap()
}

#[test]
fn directed_mpfr() {
    let mut count = 0;
    for row in include_str!("incomplete_gamma.txt").lines() {
        let mut fields = row.split_whitespace();
        let [a, x, p, q] = [(); 4].map(|_| decimal(fields.next().unwrap()));
        assert!(fields.next().is_none());
        for prec in [7, 34, 70] {
            for mode in [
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
            ] {
                let mut cx = Context::new(prec).unwrap().with_rounding(mode);
                let expected = (cx.round(&p), cx.round(&q));
                cx.clear_status();
                let lower = cx.gamma_p(&a, &x);
                assert_eq!(lower, expected.0, "P({a}, {x}) p={prec} {mode:?}");
                assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
                let upper = cx.gamma_q(&a, &x);
                assert_eq!(upper, expected.1, "Q({a}, {x}) p={prec} {mode:?}");
                assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
                count += 2;
            }
        }
    }
    assert_eq!(count, 1920);
}

#[test]
fn domains_and_work_limits() {
    let mut cx = Context::UNLIMITED;
    let zero = Decimal::ZERO;
    let one = Decimal::ONE;
    let inf = Decimal::INFINITY;
    for x in [&zero, &-&zero] {
        assert_eq!(cx.gamma_p(&one, x), zero);
        assert_eq!(cx.gamma_q(&one, x), one);
    }
    let large = Decimal::from(1_000_001);
    assert_eq!(cx.gamma_p(&large, &inf), one);
    assert_eq!(cx.gamma_q(&large, &inf), zero);
    assert_eq!(cx.clear_status(), Status::EMPTY);
    for (a, x) in [
        (&zero, &one),
        (&-&zero, &inf),
        (&-&one, &zero),
        (&one, &-&one),
        (&inf, &inf),
        (&one, &-&inf),
    ] {
        assert!(cx.gamma_p(a, x).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        assert!(cx.gamma_q(a, x).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    assert_eq!(
        cx.gamma_q(&decimal("NaN12"), &decimal("-sNaN23"))
            .to_string(),
        "-NaN23"
    );
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    assert_eq!(cx.gamma_p(&decimal("NaN12"), &zero).to_string(), "NaN12");
    assert_eq!(cx.clear_status(), Status::EMPTY);
    assert!(cx.gamma_p(&one, &one).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    let mut wide = Context::new(513).unwrap();
    assert!(wide.gamma_p(&one, &one) > Decimal::new(63, 2));
    let mut c = Context::DEFAULT;
    assert!(c.gamma_p(&large, &one) > Decimal::ZERO);
    assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
}

#[test]
fn normalization_outside_working_range() -> Result<(), Box<dyn std::error::Error>> {
    let shape: Decimal = format!("1e{}", numkit::MAX_EXPONENT).parse()?;
    let mut cx = Context::new(8)?;
    cx.raise(Status::CLAMPED);
    // The finite shape can be supplied even though its log-gamma exceeds
    // the working exponent range. Only the final failure reaches the caller.
    assert!(cx.gamma_q(&shape, &Decimal::ONE).is_nan());
    assert_eq!(cx.status(), Status::CLAMPED | Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn extreme_tails() {
    // mpmath.gammainc(a,x,inf,regularized=True) at 40 digits. As a→0
    // the leading coefficient of Q(a,x) is the exponential integral E1(x).
    let mut cx = Context::DEFAULT;
    for (a, x, q) in [
        ("1", "10000", "1.135483865314736e-4343"),
        ("0.5", "10000", "6.405961424921732e-4346"),
        ("1e-30000", "0.75", "3.403408129112300e-30001"),
        ("1000000", "1000000", "0.4998670192391274"),
    ] {
        assert_eq!(cx.gamma_q(&decimal(a), &decimal(x)), decimal(q), "{a}, {x}");
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    let one = Decimal::ONE;
    let huge = decimal("1e999999999999999");
    let tiny = decimal("1e-30000");
    cx.rounding = Rounding::Floor;
    let below = decimal("0.9999999999999999");
    assert_eq!(cx.gamma_p(&one, &huge), below);
    assert_eq!(cx.gamma_p(&tiny, &decimal("0.75")), below);
    assert_eq!(cx.gamma_q(&one, &tiny), below);
    assert_eq!(
        cx.gamma_p(&Decimal::from(2), &tiny),
        decimal("4.999999999999999e-60001")
    );
    assert_eq!(cx.gamma_p(&one, &tiny), decimal("9.999999999999999e-30001"));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    cx.rounding = Rounding::Ceiling;
    assert_eq!(cx.gamma_p(&one, &tiny), tiny);
    assert_eq!(cx.gamma_p(&Decimal::from(2), &tiny), decimal("5e-60001"));
    assert_eq!(cx.gamma_q(&one, &tiny), one);
    cx.clear_status();
    cx.traps = Status::UNDERFLOW;
    assert_eq!(
        cx.checked(|c| c.gamma_q(&one, &huge)),
        Err(Status::UNDERFLOW)
    );
    assert!(
        cx.status()
            .contains(Status::SUBNORMAL | Status::INEXACT | Status::ROUNDED)
    );
}

#[test]
fn clamped_endpoints() {
    let mut cx = Context::new(4)
        .unwrap()
        .with_exponents(-1, 1)
        .unwrap()
        .with_clamp(true);
    for x in [Decimal::ZERO, -Decimal::ZERO, Decimal::INFINITY] {
        let p = cx.gamma_p(&Decimal::ONE, &x);
        assert_eq!(cx.clear_status(), Status::CLAMPED);
        let q = cx.gamma_q(&Decimal::ONE, &x);
        assert_eq!(cx.clear_status(), Status::CLAMPED);
        assert_eq!((p.exponent(), q.exponent()), (-2, -2));
        assert!(!p.is_sign_negative() && !q.is_sign_negative());
        assert_eq!(p.is_zero(), x.is_zero());
        assert_eq!(q.is_zero(), x.is_infinite());
    }
}
