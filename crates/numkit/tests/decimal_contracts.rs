//! Decimal input, rounding, enclosures and independent reference checks.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn pi_storage_trap_is_distinct_from_invalid_input() {
    let mut cx = Context::UNLIMITED.with_traps(Status::INSUFFICIENT_STORAGE);
    cx.raise(Status::INEXACT);
    for _ in 0..2 {
        assert_eq!(cx.checked(|c| c.pi()), Err(Status::INSUFFICIENT_STORAGE));
        assert_eq!(cx.status(), Status::INEXACT | Status::INSUFFICIENT_STORAGE);
    }
    let mut cx = Context::DEFAULT.with_traps(Status::INSUFFICIENT_STORAGE);
    assert!(cx.checked(|c| c.sqrt(&Decimal::from(-1))).unwrap().is_nan());
    assert_eq!(cx.status(), Status::INVALID_OPERATION);
}

#[test]
fn decimal_contract_grid() -> Test {
    for digits in [1, 2, 16, 34, 38, 39, 70, 71, 128, 256] {
        for sign in ["", "-"] {
            for exp in [-384, -1, 0, 384] {
                let s = format!("{sign}{}e{exp}", "9".repeat(digits));
                let x: Decimal = s.parse()?;
                let mut cx = Context::new(digits)?;
                let parsed = cx.parse(&s);
                assert!(parsed.total_cmp(&x).is_eq(), "{s}");
                assert_eq!(cx.status(), Status::EMPTY, "{s}");
                let y: Decimal = x.to_string().parse()?;
                assert!(x.total_cmp(&y).is_eq());
                let mut exact = Context::UNLIMITED;
                assert!(exact.sub(&x, &x).is_zero());
                assert_eq!(exact.mul(&x, &Decimal::ONE), x);
                assert_eq!(exact.status(), Status::EMPTY);
            }
        }
    }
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
        let mut cx = Context::new(2)?.with_rounding(mode);
        let mut last = cx.round(&Decimal::new(-1101, 3));
        for n in -1100..=1100 {
            let x = Decimal::new(n, 3);
            let next = cx.round(&x);
            assert!(last <= next, "{mode:?} at {x}");
            last = next;
        }
    }
    Ok(())
}

#[test]
fn real_root_bounds_contain_exact_input_after_squaring() -> Test {
    use numkit::real::DecimalReal;
    for n in 1..=64 {
        let root = DecimalReal::from(n).sqrt();
        let x = Decimal::from(n);
        for places in [1, 4, 16] {
            let bounds = root.enclose(places)?;
            let (lo, hi) = bounds.as_bounds();
            assert!(*lo >= Decimal::ZERO && lo * lo <= x && x <= hi * hi);
            assert!(hi - lo <= Decimal::new(1, places as i32));
        }
    }
    Ok(())
}

#[test]
fn short_decimal_syntax() {
    // Every valid UTF-8 string through two bytes. No such literal can
    // exceed two digits or the exponent bound below.
    for word in 0..=u16::MAX {
        let bytes = word.to_be_bytes();
        let shortest = if word == 0 {
            0
        } else if word <= 255 {
            1
        } else {
            2
        };
        for n in shortest..=2 {
            let Ok(s) = core::str::from_utf8(&bytes[2 - n..]) else {
                continue;
            };
            let mut cx = Context::DEFAULT;
            let parsed = cx.parse(s);
            match s.parse::<Decimal>() {
                Ok(x) => {
                    assert!(parsed.total_cmp(&x).is_eq(), "{s:?}");
                    assert_eq!(cx.status(), Status::EMPTY, "{s:?}");
                }
                Err(_) => {
                    assert!(parsed.is_nan(), "{s:?}");
                    assert_eq!(
                        cx.status(),
                        Status::CONVERSION_SYNTAX | Status::INVALID_OPERATION,
                        "{s:?}"
                    );
                }
            }
        }
    }
}

#[test]
#[ignore = "requires PI_VECTOR from tools/pi_budget.py"]
fn pi_above_default_budget() -> Test {
    let reference = std::fs::read_to_string(std::env::var("PI_VECTOR")?)?;
    let mut cx = Context::new(99_969)?;
    let pi = cx.pi();
    assert_eq!(pi.precision(), 99_969);
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    let actual = pi.to_string();
    assert_eq!(actual.len(), reference.trim_end().len());
    assert_eq!(
        actual
            .bytes()
            .zip(reference.bytes())
            .position(|(a, b)| a != b),
        None,
        "first differing byte"
    );
    Ok(())
}
