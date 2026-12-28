//! Independent MPFR enclosures and decimal projection conditions.
#![cfg(feature = "alloc")]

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

fn reference(field: &str) -> Result<(&str, Status), Box<dyn std::error::Error>> {
    let (value, bits) = field.split_once(':').ok_or("missing status")?;
    let mask = bits.parse::<u16>()?;
    let mut flags = Status::EMPTY;
    for (bit, flag) in [
        (0, Status::CLAMPED),
        (5, Status::INEXACT),
        (7, Status::OVERFLOW),
        (8, Status::ROUNDED),
        (9, Status::SUBNORMAL),
        (10, Status::UNDERFLOW),
    ] {
        if mask & (1 << bit) != 0 {
            flags |= flag;
        }
    }
    Ok((value, flags))
}

type Arc = fn(&mut Context, &Decimal, usize) -> Decimal;
const ASIN: Arc = Context::asin_pi_certified_with_limit;
const ACOS: Arc = Context::acos_pi_certified_with_limit;

#[test]
fn directed_mpfr() -> Test {
    let mut count = 0;
    for line in include_str!("certified_arc_pi.txt").lines() {
        let mut fields = line.split_whitespace();
        let emin = fields.next().ok_or("missing emin")?.parse()?;
        let emax = fields.next().ok_or("missing emax")?.parse()?;
        let p = fields.next().ok_or("missing precision")?.parse()?;
        let op = fields.next().ok_or("missing operation")?;
        let f = match op {
            "asinpi" => ASIN,
            "acospi" => ACOS,
            _ => return Err("unknown function".into()),
        };
        let x: Decimal = fields.next().ok_or("missing input")?.parse()?;
        let mut cx = Context::new(p)?
            .with_exponents(emin, emax)?
            .with_clamp(true);
        for mode in MODES {
            cx.rounding = mode;
            let (value, flags) = reference(fields.next().ok_or("missing answer")?)?;
            let got = f(&mut cx, &x, 512);
            assert_eq!(got.to_string(), value, "{op} {x} {mode:?}");
            assert_eq!(cx.clear_status(), flags, "{op} {x} {mode:?}");
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 1400);
    Ok(())
}

fn check(f: Arc, x: &Decimal, reference: &str, budget: usize) -> Test {
    let proxy: Decimal = reference.parse()?;
    for (p, emin, emax) in [
        (1, 0, 0),
        (3, -1, 1),
        (16, -999_999_999_999_999_999, 999_999_999_999_999_999),
        (24, -5000, 5000),
    ] {
        for mode in MODES {
            let mut cx = Context::new(p)?
                .with_exponents(emin, emax)?
                .with_clamp(true)
                .with_rounding(mode);
            let expected = cx.round(&proxy);
            let flags = cx.clear_status();
            let got = f(&mut cx, x, budget);
            assert!(
                got.total_cmp(&expected).is_eq(),
                "{p} {mode:?} {got} vs {expected}"
            );
            assert_eq!(cx.clear_status(), flags, "{p} {mode:?}");
        }
    }
    Ok(())
}

#[test]
fn exact_cases_and_repeating_ratios() -> Test {
    for (text, sine, cosine) in [
        ("0.00", "0.00", "0.5"),
        ("-0E+15", "-0E+15", "0.5"),
        ("1.000", "0.5", "0"),
        ("-1", "-0.5", "1"),
    ] {
        let x: Decimal = text.parse()?;
        for (op, value) in [(ASIN, sine), (ACOS, cosine)] {
            let mut unlimited = Context::UNLIMITED;
            assert!(op(&mut unlimited, &x, 0).total_cmp(&value.parse()?).is_eq());
            assert_eq!(unlimited.status(), Status::EMPTY);
            check(op, &x, value, 0)?;
        }
    }
    // Nonzero repeating tails are far enough from all tested cuts
    // that a 40-place prefix carries the same rounding information.
    for negative in [false, true] {
        let x = Decimal::new(500, 3).with_sign(negative);
        let sign = if negative { "-" } else { "" };
        check(ASIN, &x, &format!("{sign}0.1{}", "6".repeat(39)), 0)?;
        let digit = if negative { "6" } else { "3" };
        check(ACOS, &x, &format!("0.{}", digit.repeat(40)), 0)?;
        for op in [ASIN, ACOS] {
            let mut exact = Context::UNLIMITED;
            assert!(op(&mut exact, &x, 0).is_nan());
            assert_eq!(exact.clear_status(), Status::INVALID_OPERATION);
        }
    }
    Ok(())
}

#[test]
fn near_both_endpoints() -> Test {
    // The correction to sqrt(2d)/π for d=1−|x| is relatively
    // smaller than d. Use 34-digit prefixes of sqrt(2), sqrt(20)
    // and sqrt(199.8) divided by π for both exponent parities.
    for (fraction, expected) in [
        (
            "9".repeat(10000),
            "0.4501581580785530347775995955033702e-5000",
        ),
        (
            "9".repeat(9999),
            "1.4235250868343541169535253528076061e-5000",
        ),
        (
            format!("{}001", "9".repeat(9998)),
            "4.4993302270159151693987078686908073e-5000",
        ),
    ] {
        let x: Decimal = format!("0.{fraction}").parse()?;
        check(ACOS, &x, expected, 64)?;
        check(ASIN, &x, "0.499999999999999999999999999999", 64)?;
        let x = -x;
        check(ACOS, &x, "0.999999999999999999999999999999", 64)?;
        check(ASIN, &x, "-0.499999999999999999999999999999", 64)?;
    }
    Ok(())
}

#[test]
fn tiny_inputs() -> Test {
    for neg in [false, true] {
        let x = "1e-999999999999999999".parse::<Decimal>()?.with_sign(neg);
        let sign = if neg { "-" } else { "" };
        check(
            ASIN,
            &x,
            &format!("{sign}3.18309886183790671537767526745E-1000000000000000000"),
            64,
        )?;
        let c = if neg {
            "0.500000000000000000000000000001"
        } else {
            "0.499999999999999999999999999999"
        };
        check(ACOS, &x, c, 64)?;
        let text = format!("{sign}1e-1000000000009999999");
        let x = text.parse()?;
        check(ASIN, &x, &text, 64)?;
        check(ACOS, &x, c, 64)?;
    }
    Ok(())
}

#[test]
fn domains_and_exhaustion() -> Test {
    let mut cx = Context::new(3)?.with_traps(Status::INSUFFICIENT_STORAGE);
    let outside: Decimal = format!("1.{}1", "0".repeat(10_000)).parse()?;
    for op in [ASIN, ACOS] {
        for bad in [
            outside.clone(),
            -outside.clone(),
            Decimal::SNAN,
            Decimal::INFINITY,
            -Decimal::INFINITY,
        ] {
            assert!(op(&mut cx, &bad, 0).is_nan());
            assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        }
        assert_eq!(op(&mut cx, &"-NaN7".parse()?, 0).to_string(), "-NaN7");
        assert_eq!(cx.status(), Status::EMPTY);
        let value = Decimal::new(3, 1);
        assert!(op(&mut cx, &value, 2).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        let mut exact = Context::UNLIMITED;
        assert!(op(&mut exact, &value, usize::MAX).is_nan());
        assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
    }
    let x = "0.3812317342691490293191919594080272946141387550410120641575526047364108".parse()?;
    cx.raise(Status::OVERFLOW);
    assert_eq!(
        cx.checked(|work| ASIN(work, &x, 32)),
        Err(Status::INSUFFICIENT_STORAGE)
    );
    assert_eq!(
        cx.clear_status(),
        Status::OVERFLOW | Status::INSUFFICIENT_STORAGE
    );
    assert_eq!(cx.asin_pi_certified(&x).to_string(), "0.125");
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}
