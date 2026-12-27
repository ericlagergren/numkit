//! Inclusive budgets for exact Decimal input.
#![cfg(feature = "alloc")]

use numkit::{
    Context,
    ConversionError::{Invalid, Range},
    Decimal, MAX_EXPONENT, MAX_PRECISION, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn preserves_sign_payload_and_scale_at_each_boundary() -> Test {
    for (s, digits, exponent) in [
        ("+INF", 0, 0),
        ("-Infinity", 0, 0),
        ("NaN", 0, 0),
        ("-sNaN", 0, 0),
        ("+NaN000", 3, 0),
        ("-sNaN0012", 4, 0),
        ("-0.00e-3", 3, 5),
        ("+0e+999", 1, 999),
        ("00000", 5, 0),
        ("100", 3, 0),
        ("1.20e-3", 3, 5),
        ("1.2e5", 2, 5),
        (".0001", 4, 4),
        ("1.E-000000000003", 1, 3),
        ("-0.00000e5", 6, 5),
    ] {
        let parse = |bytes, d, e| Decimal::parse_with_limits(s, bytes, d, e);
        let n = s.len();
        assert!(
            parse(n, digits, exponent)?.total_cmp(&s.parse()?).is_eq(),
            "{s}"
        );
        assert_eq!(parse(n - 1, digits, exponent), Err(Range), "{s}");
        if digits > 0 {
            assert_eq!(parse(n, digits - 1, exponent), Err(Range), "{s}");
        }
        if exponent > 0 {
            assert_eq!(parse(n, digits, exponent - 1), Err(Range), "{s}");
        }
    }
    Ok(())
}

#[test]
fn malformed_input_and_early_rejection() {
    for s in [
        "", ".", "e1", " 1", "1.2.3", "１", "1e", "1e+-2", "1.2e+3.", "-Inf0", "nan.4", "snan2e0",
        "NaN+3",
    ] {
        assert_eq!(
            Decimal::parse_with_limits(s, s.len(), 50, 50),
            Err(Invalid),
            "{s}"
        );
    }
    assert_eq!(Decimal::parse_with_limits("?", 0, 0, 0), Err(Range));
    assert_eq!(Decimal::parse_with_limits("000?", 4, 2, 0), Err(Range));
}

#[test]
fn promoted_coefficients_and_long_zero_runs() -> Test {
    for n in [19, 32, 38, 39, 76, 77, 100, 100_000] {
        let run = "0".repeat(n);
        for (s, digits, exp) in [
            (format!("-7{run}.3"), n + 2, 1),
            (format!("+{run}1"), n + 1, 0),
            (format!("-sNaN4{run}5"), n + 2, 0),
            (format!("-0.{run}"), n + 1, n as u64),
        ] {
            let parse = |d, e| Decimal::parse_with_limits(&s, s.len(), d, e);
            assert_eq!(parse(digits - 1, exp), Err(Range));
            if exp > 0 {
                assert_eq!(parse(digits, exp - 1), Err(Range));
            }
            assert!(parse(digits, exp)?.total_cmp(&s.parse()?).is_eq());
        }
    }
    Ok(())
}

#[test]
fn written_and_stored_exponents_obey_the_global_bound() -> Test {
    let limit = MAX_EXPONENT + MAX_PRECISION as i64;
    for e in [-limit, limit] {
        let text = format!("0e{e}");
        let x = Decimal::parse_with_limits(&text, text.len(), 1, u64::MAX)?;
        assert_eq!(x.exponent(), e);
    }
    for s in [
        format!("0e{}", limit + 1),
        format!("0.0e{}", -limit),
        format!("1.0e{}", limit + 1),
    ] {
        assert_eq!(
            Decimal::parse_with_limits(&s, s.len(), 2, u64::MAX),
            Err(Range)
        );
    }
    // Unrestricted exact input checks only the stored exponent.
    let text = format!("1.0e{}", limit + 1);
    assert_eq!(text.parse::<Decimal>()?.exponent(), limit);
    Ok(())
}

#[test]
fn long_exponents_and_context_saturation() -> Test {
    let small = format!("1e-{}2", "0".repeat(100_000));
    assert_eq!(
        Decimal::parse_with_limits(&small, small.len(), 1, 2)?.exponent(),
        -2
    );
    assert_eq!(Decimal::parse_with_limits(&small, 32, 1, 2), Err(Range));
    for sign in ["+", "-"] {
        let s = format!("1e{sign}{}", "9".repeat(100_000));
        assert_eq!(
            Decimal::parse_with_limits(&s, s.len(), 1, u64::MAX),
            Err(Range)
        );
        assert!(s.parse::<Decimal>().is_err());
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
