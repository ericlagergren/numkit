//! Exact axes and directed half-turn enclosures.

use numkit::{Context, Decimal, Status};

use super::{MODES, Test, reference};

type FnTurn = fn(&mut Context, &Decimal, usize) -> Decimal;
const S: FnTurn = Context::sin_pi_certified_with_limit;
const C: FnTurn = Context::cos_pi_certified_with_limit;
const T: FnTurn = Context::tan_pi_certified_with_limit;

#[test]
fn directed_mpfr() -> Test {
    let mut count = 0;
    for line in include_str!("../certified_turn.txt").lines() {
        let mut fields = line.split_whitespace();
        let emin = fields.next().ok_or("missing emin")?.parse()?;
        let emax = fields.next().ok_or("missing emax")?.parse()?;
        let p = fields.next().ok_or("missing precision")?.parse()?;
        let op = fields.next().ok_or("missing operation")?;
        let f = match op {
            "sinpi" => S,
            "cospi" => C,
            "tanpi" => T,
            _ => return Err("unknown function".into()),
        };
        let x: Decimal = fields.next().ok_or("missing input")?.parse()?;
        let mut cx = Context::new(p)?
            .with_exponents(emin, emax)?
            .with_clamp(true);
        for mode in MODES {
            cx.rounding = mode;
            let (expected, flags) = reference(fields.next().ok_or("missing result")?)?;
            let got = f(&mut cx, &x, 256);
            assert_eq!(got.to_string(), expected, "{op} {x} {mode:?}");
            assert_eq!(cx.clear_status(), flags, "{op} {x} {mode:?}");
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 2760);
    Ok(())
}

#[test]
fn exact_axes_and_quarters() -> Test {
    let mut cx = Context::UNLIMITED;
    for (text, sine, cosine, tangent) in [
        ("0.00", "0", "1", "0"),
        ("-0.0", "-0", "1", "-0"),
        ("1.0", "0", "-1", "-0"),
        ("-11", "-0", "-1", "0"),
        ("-20.000", "-0", "1", "-0"),
        ("0.5", "1", "0", "Infinity"),
        ("-0.500", "-1", "0", "-Infinity"),
        ("1.5", "-1", "0", "-Infinity"),
        ("-1.50", "1", "0", "Infinity"),
        ("-1e999999999999999999", "-0", "1", "-0"),
    ] {
        let x: Decimal = text.parse()?;
        assert_eq!(S(&mut cx, &x, 0).to_string(), sine);
        assert_eq!(C(&mut cx, &x, 0).to_string(), cosine);
        assert_eq!(cx.clear_status(), Status::EMPTY);
        let t = T(&mut cx, &x, 0);
        assert_eq!(t.to_string(), tangent);
        assert_eq!(
            cx.clear_status(),
            if t.is_infinite() {
                Status::DIVISION_BY_ZERO
            } else {
                Status::EMPTY
            }
        );
    }
    let odd = "9".repeat(10_000);
    let huge = format!("{odd}.500").parse()?;
    assert_eq!(S(&mut cx, &huge, 0), -Decimal::ONE);
    assert_eq!(C(&mut cx, &huge, 0), Decimal::ZERO);
    assert_eq!(T(&mut cx, &huge, 0), -Decimal::INFINITY);
    assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
    for (text, expected) in [("0.25", 1), ("-0.75", 1), ("-5.25", -1), ("17.75", -1)] {
        assert_eq!(T(&mut cx, &text.parse()?, 0), Decimal::from(expected));
        assert_eq!(cx.status(), Status::EMPTY);
    }
    Ok(())
}

#[test]
fn distant_digits_on_both_sides_of_axes() -> Test {
    let odd = "9".repeat(2_000);
    let zeros = "0".repeat(9_999);
    let nines = "9".repeat(9_999);
    // ε = 10^-10000. The displayed prefixes of πε and 1/(πε) have
    // guard digits beyond p. All relative corrections are below 10^-19997.
    let tiny = "3.14159265358979323846264338e-10000";
    let large = "3.18309886183790671537767526e9999";
    let unit = "0.999999999999999999999999";
    for (text, s, c, t) in [
        (
            format!("{odd}.{zeros}1"),
            format!("-{tiny}"),
            format!("-{unit}"),
            tiny.to_string(),
        ),
        (
            format!("{odd}.4{nines}"),
            format!("-{unit}"),
            format!("-{tiny}"),
            large.to_string(),
        ),
        (
            format!("{odd}.5{}1", "0".repeat(9_998)),
            format!("-{unit}"),
            tiny.to_string(),
            format!("-{large}"),
        ),
        (
            format!("{odd}.9{nines}"),
            format!("-{tiny}"),
            unit.to_string(),
            format!("-{tiny}"),
        ),
    ] {
        let input: Decimal = text.parse()?;
        for (f, prefix, odd_function) in [(S, s, true), (C, c, false), (T, t, true)] {
            let value: Decimal = prefix.parse()?;
            for neg in [false, true] {
                let x = input.clone().with_sign(neg);
                let y = value
                    .clone()
                    .with_sign(value.is_sign_negative() ^ (neg && odd_function));
                for mode in MODES {
                    let mut cx = Context::new(16)?.with_rounding(mode);
                    let expected = cx.round(&y);
                    let flags = cx.clear_status();
                    let got = f(&mut cx, &x, 64);
                    assert!(
                        got.total_cmp(&expected).is_eq(),
                        "{mode:?} {got} vs {expected}"
                    );
                    assert_eq!(cx.clear_status(), flags);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn tangent_approaches_unit_from_both_sides() -> Test {
    let zeros = "0".repeat(4096);
    let nines = "9".repeat(4096);
    for (input, proxy) in [
        (format!("0.24{nines}"), "0.99999999999"),
        (format!("0.25{zeros}1"), "1.00000000001"),
        (format!("0.74{nines}"), "-1.00000000001"),
        (format!("0.75{zeros}1"), "-0.99999999999"),
    ] {
        for neg in [false, true] {
            let x = input.parse::<Decimal>()?.with_sign(neg);
            let proxy: Decimal = proxy.parse()?;
            let y = if neg { -proxy } else { proxy };
            for mode in MODES {
                let mut cx = Context::new(6)?.with_rounding(mode);
                let expected = cx.round(&y);
                let flags = cx.clear_status();
                let got = T(&mut cx, &x, 6);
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
fn minimum_exponents() -> Test {
    for exponent in [
        "-999999999999999999",
        "-1000000000000000000",
        "-1000000000009999999",
    ] {
        for neg in [false, true] {
            let x = format!("1e{exponent}").parse::<Decimal>()?.with_sign(neg);
            // At the absolute minimum input exponent the product
            // remains smaller than any possible positive output here.
            let proxy = if exponent == "-1000000000009999999" {
                x.clone()
            } else {
                format!("3.14159265358979323846e{exponent}")
                    .parse::<Decimal>()?
                    .with_sign(neg)
            };
            for mode in MODES {
                let mut cx = Context::new(16)?.with_rounding(mode);
                let expected = cx.round(&proxy);
                let flags = cx.clear_status();
                for f in [S, T] {
                    assert!(f(&mut cx, &x, 64).total_cmp(&expected).is_eq());
                    assert_eq!(cx.clear_status(), flags);
                }
                let c = cx.round(&"0.999999999999999999".parse()?);
                let flags = cx.clear_status();
                assert!(C(&mut cx, &x, 64).total_cmp(&c).is_eq());
                assert_eq!(cx.clear_status(), flags);
            }
        }
    }
    Ok(())
}

#[test]
fn limits_and_specials() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-1, 1)?.with_clamp(true);
    for f in [S, C, T] {
        assert_eq!(f(&mut cx, &"-NaN4".parse()?, 0).to_string(), "-NaN4");
        assert_eq!(cx.clear_status(), Status::EMPTY);
        for x in [Decimal::INFINITY, -Decimal::INFINITY, Decimal::SNAN] {
            assert!(f(&mut cx, &x, 0).is_nan());
            assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        }
        assert!(f(&mut cx, &Decimal::new(1, 1), 2).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    assert_eq!(S(&mut cx, &-Decimal::ONE, 0).to_string(), "-0.0");
    assert_eq!(cx.clear_status(), Status::CLAMPED);
    let hard = "0.03973267965562198326186693011025828306899776102144337567056".parse()?;
    cx.raise(Status::OVERFLOW);
    cx.traps = Status::INSUFFICIENT_STORAGE;
    assert_eq!(
        cx.checked(|work| S(work, &hard, 32)),
        Err(Status::INSUFFICIENT_STORAGE)
    );
    assert_eq!(
        cx.clear_status(),
        Status::INSUFFICIENT_STORAGE | Status::OVERFLOW
    );
    assert_eq!(S(&mut cx, &hard, 96).to_string(), "0.124");
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}
