//! Regularized incomplete gamma against directed MPFR and independent tails.
#![cfg(test)]
#![cfg(feature = "alloc")]

use numkit::{BigUint, Context, Decimal, Rounding, Status};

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
            for mode in MODES {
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
    assert_eq!(cx.gamma_p(&one, &decimal("-NaN23")).to_string(), "-NaN23");
    assert_eq!(cx.clear_status(), Status::EMPTY);
    for a in [one.clone(), Decimal::from(2), decimal("2.5")] {
        assert!(cx.gamma_p(&a, &one).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        assert!(cx.gamma_q(&a, &one).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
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

// Bound −ln(1−r) by summing r^k/k in units of 10^−125. For 0 < r ≤ 1/2,
// each power loses less than two units under repeated truncation, and each
// division by k drops less than one more. The remaining series is bounded
// by 2^−512, less than one unit.
fn log_bracket(percent: u32) -> [Decimal; 2] {
    let mut power = BigUint::from(10u8).pow(125);
    let mut lo = BigUint::ZERO;
    for k in 1u32..=512 {
        power = power * percent / 100u8;
        lo += &power / k;
    }
    let hi = &lo + (3 * 512 + 1u32);
    [lo, hi].map(|n| decimal(&format!("{n}e-125")))
}

// At either endpoint both probabilities are less than 10^−121 from
// their targets, on known sides. A shift of 0.0001 selects the same
// side of every grid point and midpoint at one or two significant digits.
fn check_bracket(a: &Decimal, percent: i128, ends: [Decimal; 2]) {
    let count = i64::try_from(a).unwrap() - 1;
    for (x, shift) in ends.into_iter().zip([-1, 1]) {
        let p = 100 * percent + shift;
        for precision in [1, 2] {
            for mode in MODES {
                let mut c = Context::new(precision).unwrap().with_rounding(mode);
                let lower = c.round(&Decimal::new(p, 4));
                let upper = c.round(&Decimal::new(10000 - p, 4));
                c.clear_status();
                assert_eq!(c.gamma_p(a, &x), lower, "P {x} {precision} {mode:?}");
                assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
                assert_eq!(c.gamma_q(a, &x), upper, "Q {x} {precision} {mode:?}");
                assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
                assert_eq!(c.poisson_sf(count, &x), lower);
                assert_eq!(c.poisson_cdf(count, &x), upper);
                assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
            }
        }
    }
}

#[test]
fn unit_shape_rounding_boundaries() {
    // P(1,x) increases with derivative below one. At x = −ln(1−r)
    // P = r and Q = 1−r.
    for percent in [45, 50] {
        check_bracket(&decimal("1.00"), percent.into(), log_bracket(percent));
    }
}

#[test]
fn integer_shape_rounding_boundaries() {
    // Bisect the regularized lower tail in Arb at 205 decimal places.
    // With grid spacing 10^−125, the next point crosses the stated
    // percentage. Independently checked by the regularized upper tail.
    for (a, percent, x) in [
        (
            "2.00",
            45,
            concat!(
                "1523473212136418152489252297632445327893666711056535064409198964",
                "48574717768907669923834599851798779587765398845320007934896693e-125"
            ),
        ),
        (
            "64",
            55,
            concat!(
                "6467447919460510081712372847764281795503666865504453910968587158",
                "831793820901662294172288569350635469843041319174162773224182352e-125"
            ),
        ),
    ] {
        let lo = decimal(x);
        let hi = { Context::UNLIMITED }.add(&lo, &Decimal::new(1, 125));
        let a = decimal(a);
        check_bracket(&a, percent, [lo, hi]);
    }
}

#[test]
fn unit_shape_tiny_lower_tail() {
    // With etiny = −4, x is exactly half the least subnormal.
    // 0 < 1−exp(−x) < x. The rounded zero must still be positive.
    let x = Decimal::new(5, 5);
    let flags = Status::INEXACT | Status::ROUNDED | Status::UNDERFLOW | Status::SUBNORMAL;
    for mode in MODES {
        let mut c = Context::new(3)
            .unwrap()
            .with_exponents(-2, 2)
            .unwrap()
            .with_rounding(mode)
            .with_traps(Status::UNDERFLOW | Status::DIVISION_BY_ZERO);
        let positive = matches!(
            mode,
            Rounding::Up | Rounding::Ceiling | Rounding::ZeroFiveUp
        );
        let p = c.gamma_p(&Decimal::ONE, &x);
        assert_eq!(p, Decimal::new(i128::from(positive), 4));
        assert_eq!(p.exponent(), -4);
        assert!(!p.is_sign_negative());
        let expected = if positive {
            flags
        } else {
            flags | Status::CLAMPED
        };
        assert_eq!(c.clear_status(), expected);
        c.raise(Status::DIVISION_BY_ZERO);
        assert_eq!(
            c.checked(|cx| cx.gamma_p(&Decimal::ONE, &x)),
            Err(Status::UNDERFLOW)
        );
        assert_eq!(c.rounding, mode);
        assert_eq!(c.clear_status(), expected | Status::DIVISION_BY_ZERO);
    }
}

#[test]
fn unit_shape_exact_context() {
    let one = Decimal::ONE;
    let [x, _] = log_bracket(45);
    let mut c = Context::UNLIMITED;
    for endpoint in [-Decimal::ZERO, Decimal::ZERO, Decimal::INFINITY] {
        let (p, q) = if endpoint.is_zero() {
            (Decimal::ZERO, Decimal::ONE)
        } else {
            (Decimal::ONE, Decimal::ZERO)
        };
        assert_eq!(c.gamma_p(&one, &endpoint), p);
        assert_eq!(c.gamma_q(&one, &endpoint), q);
        assert_eq!(c.clear_status(), Status::EMPTY);
    }
    assert!(c.gamma_p(&one, &x).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert!(c.gamma_q(&one, &x).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
}

#[test]
fn unit_shape_beyond_general_precision_limit() {
    let one = Decimal::ONE;
    let x = Decimal::new(1, 525);
    let mut c = Context::new(513).unwrap().with_rounding(Rounding::Floor);
    // P is below x by less than x², and Q is below one by less than x.
    // Each is between the given number and its closest lower neighbor.
    let nines = "9".repeat(513);
    assert_eq!(c.gamma_p(&one, &x), decimal(&format!("{nines}e-1038")));
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(c.gamma_q(&one, &x), decimal(&format!("0.{nines}")));
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.gamma_p(&one, &x), x);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(c.gamma_q(&one, &x), one);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
}

#[test]
fn integer_shape_tiny_lower_tail() {
    // At two digits x²/2 is exactly half the least subnormal. The
    // integral lies strictly below it even at this exponent gap.
    let x = decimal("1e-500000000000000000");
    let a = Decimal::from(2);
    let mut c = Context::new(2).unwrap();
    for mode in MODES {
        c.rounding = mode;
        let p = c.gamma_p(&a, &x);
        let positive = matches!(
            mode,
            Rounding::Up | Rounding::Ceiling | Rounding::ZeroFiveUp
        );
        assert_eq!(p.coefficient(), BigUint::from(u8::from(positive)));
        assert_eq!(p.exponent(), c.etiny());
        assert!(!p.is_sign_negative());
        let mut expected =
            Status::INEXACT | Status::ROUNDED | Status::SUBNORMAL | Status::UNDERFLOW;
        if !positive {
            expected |= Status::CLAMPED;
        }
        assert_eq!(c.clear_status(), expected);
    }
}

#[test]
fn integer_shape_restores_underflowed_exponential() {
    // Arb, 205 decimal places. The polynomial rescales exp(−x) from
    // below the context's exponent range to a normal probability.
    let x = Decimal::from(2_302_585_092_994_046_200u64);
    let q = decimal("2.71776807092690357469129826555634449215442098247786e-999999999999999155");
    for mode in MODES {
        let mut c = Context::new(34).unwrap().with_rounding(mode);
        let expected = c.round(&q);
        c.clear_status();
        assert_eq!(c.gamma_q(&Decimal::from(64), &x), expected);
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
}

#[test]
fn integer_shape_beyond_guarded_precision_limit() {
    // Q(2, 1) = 2/e. Compare independently rounded bounds on this
    // expression at a precision that the noninteger path rejects.
    let mut lower = Context::new(550).unwrap().with_rounding(Rounding::Floor);
    let mut upper = lower.with_rounding(Rounding::Ceiling);
    let e_lo = lower.exp_certified(&Decimal::ONE);
    let e_hi = upper.exp_certified(&Decimal::ONE);
    let lo = lower.div(&Decimal::from(2), &e_hi);
    let hi = upper.div(&Decimal::from(2), &e_lo);
    for mode in MODES {
        let mut c = Context::new(513).unwrap().with_rounding(mode);
        let expected = c.round(&lo);
        assert!(c.round(&hi).total_cmp(&expected).is_eq());
        c.clear_status();
        assert!(
            c.gamma_q(&Decimal::from(2), &Decimal::ONE)
                .total_cmp(&expected)
                .is_eq()
        );
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
}

#[test]
fn integer_shape_at_series_cutoff() {
    // Independently rounded Arb values on both sides of the series cutoff.
    let a = Decimal::from(64);
    for mode in MODES {
        let mut c = Context::new(1).unwrap().with_rounding(mode);
        let p = c.round(&decimal("0.51662398750382649816821529"));
        let q = c.round(&decimal("0.48337601249617350183178471"));
        c.clear_status();
        assert_eq!(c.gamma_p(&a, &a), p);
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
        assert_eq!(c.gamma_q(&a, &a), q);
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
}
