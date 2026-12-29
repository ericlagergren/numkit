//! Exact Decimal input: signs, payloads, long digit runs and exponents.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, MAX_EXPONENT, ParseError, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn preserves_sign_payload_and_scale() -> Test {
    for (s, digits, exponent) in [
        ("+INF", 1, 0),
        ("-Infinity", 1, 0),
        ("NaN", 1, 0),
        ("-sNaN", 1, 0),
        ("+NaN000", 1, 0),
        ("-sNaN0012", 2, 0),
        ("-0.00e-3", 1, -5),
        ("+0e+999", 1, 999),
        ("00000", 1, 0),
        ("100", 3, 0),
        ("1.20e-3", 3, -5),
        ("1.2e5", 2, 4),
        (".0001", 1, -4),
        ("1.E-000000000003", 1, -3),
        ("-0.00000e5", 1, 0),
    ] {
        let x: Decimal = s.parse()?;
        assert_eq!(x.is_sign_negative(), s.starts_with('-'), "{s}");
        assert_eq!(x.precision(), digits, "{s}");
        assert_eq!(x.exponent(), exponent, "{s}");
        assert!(x.to_string().parse::<Decimal>()?.total_cmp(&x).is_eq());
    }
    Ok(())
}

#[test]
fn malformed_input() {
    for s in [
        "", ".", "e1", " 1", "1.2.3", "１", "1e", "1e+-2", "1.2e+3.", "-Inf0", "nan.4", "snan2e0",
        "NaN+3",
    ] {
        assert_eq!(s.parse::<Decimal>(), Err(ParseError), "{s}");
    }
}

#[test]
fn promoted_coefficients_and_long_zero_runs() -> Test {
    for n in [19, 32, 38, 39, 76, 77, 100, 100_000] {
        let run = "0".repeat(n);
        for (s, digits, exp) in [
            (format!("-7{run}.3"), n + 2, -1),
            (format!("+{run}1"), 1, 0),
            (format!("-sNaN4{run}5"), n + 2, 0),
            (format!("-0.{run}"), 1, -(n as i64)),
        ] {
            let x: Decimal = s.parse()?;
            assert_eq!((x.precision(), x.exponent()), (digits, exp));
            assert!(x.to_string().parse::<Decimal>()?.total_cmp(&x).is_eq());
        }
    }
    Ok(())
}

#[test]
fn stored_exponents_obey_the_global_bound() -> Test {
    let limit = MAX_EXPONENT + Context::MAX_PRECISION as i64;
    for e in [-limit, limit] {
        let text = format!("0e{e}");
        let x = text.parse::<Decimal>()?;
        assert_eq!(x.exponent(), e);
    }
    for s in [format!("0e{}", limit + 1), format!("0.0e{}", -limit)] {
        assert_eq!(s.parse::<Decimal>(), Err(ParseError));
    }
    // Exact input checks only the stored exponent.
    let text = format!("1.0e{}", limit + 1);
    assert_eq!(text.parse::<Decimal>()?.exponent(), limit);
    Ok(())
}

#[test]
fn long_exponents_and_context_saturation() -> Test {
    let small = format!("1e-{}2", "0".repeat(100_000));
    assert_eq!(small.parse::<Decimal>()?.exponent(), -2);
    for sign in ["+", "-"] {
        let s = format!("1e{sign}{}", "9".repeat(100_000));
        assert_eq!(s.parse::<Decimal>(), Err(ParseError));
        let mut cx = Context::DECIMAL64;
        let x = cx.parse(&s);
        if sign == "+" {
            assert!(x.is_infinite());
            assert!(cx.clear_status().contains(Status::OVERFLOW));
        } else {
            assert!(x.is_zero());
            assert!(cx.clear_status().contains(Status::UNDERFLOW));
        }
    }
    Ok(())
}
