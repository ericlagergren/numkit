//! Real Lambert W branches near the fold, through zero and at large magnitudes.
#![cfg(feature = "special")]

use numkit::{Context, Decimal, Rounding, Status};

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

type Test = Result<(), Box<dyn std::error::Error>>;

fn evaluate(cx: &mut Context, x: &Decimal, lower: bool) -> Decimal {
    if lower {
        cx.lambert_wm1(x)
    } else {
        cx.lambert_w0(x)
    }
}

#[test]
fn mpmath_both_branches() -> Test {
    let mut count = 0;
    for row in include_str!("lambert_w.txt").lines() {
        let mut fields = row.split_whitespace();
        let lower = fields.next() == Some("-1");
        let x: Decimal = fields.next().unwrap().parse()?;
        let expected: Decimal = fields.next().unwrap().parse()?;
        for mode in MODES {
            for p in [16, 68] {
                let mut cx = Context::new(p)?.with_rounding(mode);
                let mut reference = cx;
                assert_eq!(
                    evaluate(&mut cx, &x, lower),
                    reference.round(&expected),
                    "{row}, p = {p}, {mode:?}, {:?}",
                    cx.status()
                );
                assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
            }
        }
        count += 1;
    }
    assert_eq!(count, 29);
    Ok(())
}

#[test]
fn exceptional_inputs_and_precision_limit() -> Test {
    let mut cx = Context::DEFAULT;
    for zero in [Decimal::ZERO, -Decimal::ZERO] {
        assert!(cx.lambert_w0(&zero).total_cmp(&zero).is_eq());
        assert_eq!(cx.lambert_wm1(&zero), Decimal::NEG_INFINITY);
        assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
    }
    assert_eq!(cx.lambert_w0(&Decimal::INFINITY), Decimal::INFINITY);
    for x in [Decimal::ONE, Decimal::INFINITY] {
        assert!(cx.lambert_wm1(&x).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    for lower in [false, true] {
        // The decimal immediately outside the domain on the 10^-100 grid.
        let outside = "-3678794411714423215955237701614608674458111310317678345078368016974614957448998033571472743459196438e-100".parse()?;
        for x in [
            outside,
            Decimal::new(-4, 1),
            -Decimal::ONE,
            Decimal::NEG_INFINITY,
        ] {
            assert!(evaluate(&mut cx, &x, lower).is_nan());
            assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        }
        assert_eq!(
            evaluate(&mut cx, &"-NaN7".parse()?, lower).to_string(),
            "-NaN7"
        );
        assert_eq!(cx.status(), Status::EMPTY);
        assert_eq!(
            evaluate(&mut cx, &"sNaN8".parse()?, lower).to_string(),
            "NaN8"
        );
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        for mut cx in [Context::UNLIMITED, Context::new(513)?] {
            let y = evaluate(&mut cx, &Decimal::new(-1, 1), lower);
            if numkit::FloatContext::is_unlimited(&cx) {
                assert!(y.is_nan());
                assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
            } else {
                assert!(y.is_finite() && y.precision() == 513);
                assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
            }
        }
    }
    Ok(())
}

#[test]
fn one_sided_near_zero_and_destination_range() -> Test {
    let mut cx = Context::new(14)?;
    for s in [
        "1e-50000",
        "-1e-50000",
        "1e-999999999999999999",
        "-1e-999999999999999999",
    ] {
        let x: Decimal = s.parse()?;
        let mut flags = Status::ROUNDED | Status::INEXACT;
        if s == "1e-999999999999999999" {
            // Positive W0 is just below the smallest normal value.
            flags |= Status::UNDERFLOW | Status::SUBNORMAL;
        }
        cx.rounding = Rounding::Floor;
        assert_eq!(cx.lambert_w0(&x), cx.next_minus(&x));
        assert_eq!(cx.clear_status(), flags, "{s}");
        cx.rounding = Rounding::Ceiling;
        assert_eq!(cx.lambert_w0(&x), x);
        assert_eq!(cx.clear_status(), flags, "{s}");
    }
    let mut tiny = Context::new(5)?.with_exponents(-2, 2)?.with_clamp(true);
    let x: Decimal = "-1e-1000".parse()?;
    let z = tiny.lambert_w0(&x);
    assert!(z.is_zero() && z.is_sign_negative());
    assert!(tiny.clear_status().contains(Status::UNDERFLOW));
    assert_eq!(tiny.lambert_wm1(&x), Decimal::NEG_INFINITY);
    assert_eq!(
        tiny.clear_status(),
        Status::OVERFLOW | Status::ROUNDED | Status::INEXACT
    );
    Ok(())
}

#[test]
fn monotone_branches_and_inverse() -> Test {
    let mut work = Context::new(88)?;
    let mut cx = Context::new(72)?;
    let mut principal = -Decimal::ONE;
    let mut lower = -Decimal::ONE;
    for x in ["-0.367879", "-0.36", "-0.25", "-0.1", "-1e-23", "-1e-200"] {
        let x: Decimal = x.parse()?;
        let a = work.lambert_w0(&x);
        let b = work.lambert_wm1(&x);
        assert!(a > principal && b < lower);
        for w in [&a, &b] {
            let e = work.exp(w);
            assert_eq!(cx.mul(w, &e), x);
        }
        principal = a;
        lower = b;
    }
    Ok(())
}

#[test]
fn refine_at_the_branch_point() -> Test {
    let mut wide = Context::new(512)?;
    let omega = wide.lambert_w0(&Decimal::ONE);
    let e = wide.exp(&omega);
    let mut verify = Context::new(507)?;
    assert_eq!(verify.mul(&omega, &e), Decimal::ONE);
    // The distance from the branch point is below 10^-2048.
    // W₀ differs from -1 by less than 10^-1023.
    let mut down = Context::new(2048)?.with_rounding(Rounding::Floor);
    let cut = down.exp_certified(&(-Decimal::ONE));
    assert!(cut.is_finite());
    verify.clear_status();
    assert_eq!(verify.lambert_w0(&(-cut)), -Decimal::ONE);
    assert_eq!(verify.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}
