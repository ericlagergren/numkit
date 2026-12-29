//! Independent MPFR bounds, resource exhaustion and exceptional conditions.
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

#[test]
fn directed_mpfr() -> Test {
    let input = include_str!("certified_shifted_powers.txt");
    let mut count = 0;
    for line in input.lines() {
        let mut fields = line.split_whitespace();
        let emin = fields.next().ok_or("missing emin")?.parse()?;
        let emax = fields.next().ok_or("missing emax")?.parse()?;
        let p = fields.next().ok_or("missing precision")?.parse()?;
        let op = fields.next().ok_or("missing power")?;
        let f = match op {
            "exp2m1" => Context::exp2m1_certified,
            "exp10m1" => Context::exp10m1_certified,
            _ => return Err("unknown shifted power".into()),
        };
        let x: Decimal = fields.next().ok_or("missing argument")?.parse()?;
        let mut cx = Context::new(p)?
            .with_exponents(emin, emax)?
            .with_clamp(true);
        for mode in MODES {
            cx.rounding = mode;
            let (number, bits) = fields
                .next()
                .and_then(|pair| pair.split_once(':'))
                .ok_or("missing result or flags")?;
            let mask = bits.parse::<u16>()?;
            let mut expected = Status::EMPTY;
            for (bit, flag) in [
                (0, Status::CLAMPED),
                (5, Status::INEXACT),
                (7, Status::OVERFLOW),
                (8, Status::ROUNDED),
                (9, Status::SUBNORMAL),
                (10, Status::UNDERFLOW),
            ] {
                if mask & (1 << bit) != 0 {
                    expected |= flag;
                }
            }
            let got = f(&mut cx, &x);
            let flags = cx.clear_status();
            assert_eq!(got.to_string(), number, "{op} {x} {mode:?} {flags:?}");
            assert_eq!(flags, expected, "{op} {x} {mode:?}");
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 1020);
    Ok(())
}

type Function = fn(&mut Context, &Decimal) -> Decimal;
const TWO: Function = Context::exp2m1_certified;
const TEN: Function = Context::exp10m1_certified;

#[test]
fn integer_cutoffs_and_midpoints() -> Test {
    for (f, base) in [(TWO, 2u8), (TEN, 10)] {
        for n in 1..=80u32 {
            let positive = numkit::BigUint::from(base).pow(n) - 1u8;
            let negative =
                numkit::BigUint::from(10u8).pow(n) - numkit::BigUint::from(10 / base).pow(n);
            for (sign, answer) in [(1, positive.to_string()), (-1, format!("-0.{negative}"))] {
                let x = Decimal::new(i128::from(n) * sign * 100, 2);
                let value: Decimal = answer.parse()?;
                let mut exact = Context::UNLIMITED;
                assert!(f(&mut exact, &x).total_cmp(&value).is_eq());
                assert_eq!(exact.status(), Status::EMPTY);
                for mode in MODES {
                    for (p, emax) in [(1, 0), (2, 2), (3, 2), (5, 5), (18, 99)] {
                        let mut cx = Context::new(p)?
                            .with_exponents(-2, emax)?
                            .with_rounding(mode)
                            .with_clamp(true);
                        let expected = cx.round(&value);
                        let flags = cx.clear_status();
                        let y = f(&mut cx, &x);
                        assert!(
                            y.total_cmp(&expected).is_eq(),
                            "{base} {x} {mode:?} {p} {y} vs {expected}"
                        );
                        assert_eq!(cx.clear_status(), flags, "{base} {x} {mode:?} {p}");
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn symbolic_nines_at_maximum_exponent() -> Test {
    let n: Decimal = "1e18".parse()?;
    let huge: Decimal = "1e999999999999999999".parse()?;
    let long: Decimal = "9".repeat(10_000).parse()?;
    let padded: Decimal = format!("10000.{}", "0".repeat(10_000)).parse()?;
    for mode in MODES {
        for p in [1, 7] {
            let mut cx = Context::new(p)?.with_rounding(mode).with_clamp(true);
            let expected = cx.round(&long);
            let flags = cx.clear_status();
            assert!(TEN(&mut cx, &padded).total_cmp(&expected).is_eq());
            assert_eq!(cx.clear_status(), flags);

            // The first omitted nine is sufficient even when carrying
            // through all the retained digits would trigger overflow.
            let expected = cx.round(&"9.9999999e999999999999999999".parse()?);
            let flags = cx.clear_status();
            assert!(TEN(&mut cx, &n).total_cmp(&expected).is_eq());
            assert_eq!(cx.clear_status(), flags);

            for f in [TWO, TEN] {
                let expected = cx.round(&"-0.9999999999".parse()?);
                let flags = cx.clear_status();
                assert!(f(&mut cx, &-huge.clone()).total_cmp(&expected).is_eq());
                assert_eq!(cx.clear_status(), flags);
                let y = f(&mut cx, &huge);
                assert!(!y.is_nan());
                assert_eq!(
                    cx.clear_status(),
                    Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
                );
            }
        }
    }
    Ok(())
}

#[test]
fn tiny_signed_inputs_and_pre_rounding_tininess() -> Test {
    let mut cx = Context::new(16)?;
    for (x, binary, decimal) in [
        (
            "1e-999999999999999999",
            "6.93147180559945E-1000000000000000000",
            "2.302585092994046E-999999999999999999",
        ),
        (
            "-1e-999999999999999999",
            "-6.93147180559945E-1000000000000000000",
            "-2.302585092994046E-999999999999999999",
        ),
    ] {
        let value = x.parse()?;
        let inexact = Status::ROUNDED | Status::INEXACT;
        assert_eq!(cx.exp2m1_certified(&value).to_string(), binary);
        assert_eq!(
            cx.clear_status(),
            inexact | Status::SUBNORMAL | Status::UNDERFLOW
        );
        assert_eq!(cx.exp10m1_certified(&value).to_string(), decimal);
        assert_eq!(cx.clear_status(), inexact);
    }
    Ok(())
}

#[test]
fn ambiguity_and_quiet_retries() -> Test {
    for (f, text, want) in [
        (
            TWO,
            "1.803368801111204259199905851252365171783307442691232417669311758663886411265931281E-70",
            "1.3E-70",
        ),
        (
            TEN,
            "-5.428681023790647845639111486457563528679962572545832076430672289573308454403448670E-71",
            "-1.2E-70",
        ),
    ] {
        let mut cx = Context::new(2)?.with_traps(Status::INSUFFICIENT_STORAGE | Status::INEXACT);
        let x = text.parse()?;
        cx.raise(Status::OVERFLOW);
        assert_eq!(f(&mut cx, &x).to_string(), want);
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert_eq!(
            cx.clear_status(),
            Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
        );
    }
    Ok(())
}

#[test]
fn specials_and_exact_contexts() -> Test {
    for (f, base) in [(TWO, 2), (TEN, 10)] {
        let mut cx = Context::new(6)?;
        for x in ["0.00", "-0E+3", "Infinity", "-NaN7"] {
            assert_eq!(f(&mut cx, &x.parse()?).to_string(), x);
            assert_eq!(cx.status(), Status::EMPTY);
        }
        assert_eq!(f(&mut cx, &-Decimal::INFINITY), -Decimal::ONE);
        assert_eq!(cx.status(), Status::EMPTY);
        assert_eq!(f(&mut cx, &"-sNaN8".parse()?).to_string(), "-NaN8");
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        let mut exact = Context::UNLIMITED;
        assert!(f(&mut exact, &"0.1".parse()?).is_nan());
        assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
        for n in [-11, 100_001] {
            let y = f(&mut exact, &Decimal::from(n));
            let base = Decimal::from(base);
            let power = if n < 0 {
                &Decimal::ONE / &exact.powi(&base, 11)
            } else {
                exact.powi(&base, 100_001)
            };
            assert_eq!(y, power - Decimal::ONE);
            assert_eq!(exact.clear_status(), Status::EMPTY);
        }
    }
    Ok(())
}
