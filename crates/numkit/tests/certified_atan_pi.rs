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

#[test]
fn directed_mpfr() -> Test {
    let mut count = 0;
    for line in include_str!("certified_atan_pi.txt").lines() {
        let mut fields = line.split_whitespace();
        let emin = fields.next().ok_or("missing emin")?.parse()?;
        let emax = fields.next().ok_or("missing emax")?.parse()?;
        let p = fields.next().ok_or("missing precision")?.parse()?;
        let y: Decimal = fields.next().ok_or("missing y")?.parse()?;
        let x: Decimal = fields.next().ok_or("missing x")?.parse()?;
        let mut cx = Context::new(p)?
            .with_exponents(emin, emax)?
            .with_clamp(true);
        for mode in MODES {
            cx.rounding = mode;
            let (value, flags) = reference(fields.next().ok_or("missing answer")?)?;
            let got = cx.atan2_pi_certified_with_limit(&y, &x, 512);
            assert_eq!(got.to_string(), value, "{y} {x} {mode:?}");
            assert_eq!(cx.clear_status(), flags, "{y} {x} {mode:?}");
            if x == Decimal::ONE {
                assert!(got.total_cmp(&cx.atan_pi_certified(&y)).is_eq());
                assert_eq!(cx.clear_status(), flags);
            }
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 1120);
    Ok(())
}

#[test]
fn axes_and_diagonals() -> Test {
    for (y, x, positive, negative) in [
        ("0.00", "0", "0", "1"),
        ("0e10", "1", "0", "1"),
        ("0", "Infinity", "0", "1"),
        ("17.25", "Infinity", "0", "1"),
        ("1", "0", "0.5", "0.5"),
        ("Infinity", "0", "0.5", "0.5"),
        ("Infinity", "1", "0.5", "0.5"),
        ("Infinity", "Infinity", "0.25", "0.75"),
        ("1.000", "1", "0.25", "0.75"),
        (
            "10e-1000000000000000000",
            "1e-999999999999999999",
            "0.25",
            "0.75",
        ),
    ] {
        for neg_y in [false, true] {
            let y = y.parse::<Decimal>()?.with_sign(neg_y);
            for (neg_x, answer) in [(false, positive), (true, negative)] {
                let x = x.parse::<Decimal>()?.with_sign(neg_x);
                let exact = answer.parse::<Decimal>()?.with_sign(neg_y);
                let mut unlimited = Context::UNLIMITED;
                let z = unlimited.atan2_pi_certified_with_limit(&y, &x, 0);
                assert!(z.total_cmp(&exact).is_eq());
                assert_eq!(unlimited.status(), Status::EMPTY);
                for (p, emin, emax) in [(1, 0, 0), (1, -3, 3), (5, -1, 1)] {
                    for mode in MODES {
                        let mut cx = Context::new(p)?
                            .with_exponents(emin, emax)?
                            .with_clamp(true)
                            .with_rounding(mode);
                        let expected = cx.round(&exact);
                        let flags = cx.clear_status();
                        let got = cx.atan2_pi_certified_with_limit(&y, &x, 0);
                        assert!(got.total_cmp(&expected).is_eq(), "{y} {x} {p} {mode:?}");
                        assert_eq!(cx.clear_status(), flags);
                        if x == Decimal::ONE {
                            let unary = cx.atan_pi_certified_with_limit(&y, 0);
                            assert!(unary.total_cmp(&expected).is_eq());
                            assert_eq!(cx.clear_status(), flags);
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

/// Exercise signs, pre-rounding underflow and directed modes using a
/// short decimal on the same side of the exact limiting fraction.
fn witness(y: &str, x: &str, proxy: &str) -> Test {
    let x: Decimal = x.parse()?;
    for negative in [false, true] {
        let y = y.parse::<Decimal>()?.with_sign(negative);
        let proxy = proxy.parse::<Decimal>()?.with_sign(negative);
        for p in [1, 6] {
            for mode in MODES {
                let mut cx = Context::new(p)?.with_rounding(mode);
                let expected = cx.round(&proxy);
                let flags = cx.clear_status();
                let got = cx.atan2_pi_certified_with_limit(&y, &x, p + 2);
                assert!(
                    got.total_cmp(&expected).is_eq(),
                    "{mode:?} {got} vs {expected}"
                );
                assert_eq!(cx.clear_status(), flags);
            }
        }
    }
    Ok(())
}

#[test]
fn adjacent_diagonals() -> Test {
    let below = format!("0.{}", "9".repeat(10_000));
    let above = format!("1.{}1", "0".repeat(10_000));
    witness(&below, "1", "0.24999999999")?;
    witness(&above, "1", "0.25000000001")?;
    witness(&below, "-1", "0.75000000001")?;
    witness(&above, "-1", "0.74999999999")?;
    witness(
        "1.00000000000001e999999999999999999",
        "1e999999999999999999",
        "0.25000000001",
    )?;
    witness(
        "9.99999999999999e-1000000000000000000",
        "-1e-999999999999999999",
        "0.75000000001",
    )?;
    Ok(())
}

#[test]
fn extreme_exponent_gaps() -> Test {
    let tiny = "1e-1000000000009999999";
    let huge = "1e999999999999999999";
    witness(huge, tiny, "0.49999999999")?;
    witness(huge, &format!("-{tiny}"), "0.50000000001")?;
    witness(tiny, &format!("-{huge}"), "0.99999999999")?;
    for mode in MODES {
        for neg in [false, true] {
            let mut cx = Context::new(16)?.with_rounding(mode);
            for (y, x, expected) in [
                (tiny, huge, tiny),
                (
                    "1e-999999999999999999",
                    "1",
                    "3.183098861837906715377675E-1000000000000000000",
                ),
                ("1", huge, "3.183098861837906715377675E-1000000000000000000"),
            ] {
                let y = y.parse::<Decimal>()?.with_sign(neg);
                let x = x.parse::<Decimal>()?;
                let expected = cx.round(&expected.parse::<Decimal>()?.with_sign(neg));
                let flags = cx.clear_status();
                let got = cx.atan2_pi_certified_with_limit(&y, &x, 64);
                assert!(
                    got.total_cmp(&expected).is_eq(),
                    "{mode:?} {got} vs {expected}"
                );
                assert_eq!(cx.clear_status(), flags);
            }
        }
    }
    Ok(())
}

#[test]
fn ambiguity_and_specials() -> Test {
    let mut cx = Context::new(3)?.with_traps(Status::INSUFFICIENT_STORAGE);
    assert_eq!(
        cx.atan2_pi_certified_with_limit(&Decimal::INFINITY, &"-NaN4".parse()?, 0)
            .to_string(),
        "-NaN4"
    );
    assert_eq!(cx.status(), Status::EMPTY);
    assert!(cx.atan_pi_certified_with_limit(&Decimal::SNAN, 0).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);

    let x = "0.41237445509768336110562760808163841982767210707465942294744731205885659234539509"
        .parse()?;
    cx.raise(Status::OVERFLOW);
    assert_eq!(
        cx.checked(|work| work.atan_pi_certified_with_limit(&x, 40)),
        Err(Status::INSUFFICIENT_STORAGE)
    );
    assert_eq!(
        cx.clear_status(),
        Status::INSUFFICIENT_STORAGE | Status::OVERFLOW
    );
    assert_eq!(
        cx.atan_pi_certified_with_limit(&x, 120).to_string(),
        "0.125"
    );
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    let mut exact = Context::UNLIMITED;
    assert!(exact.atan_pi_certified(&x).is_nan());
    assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
    assert!(cx.atan_pi_certified_with_limit(&x, 1).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}
