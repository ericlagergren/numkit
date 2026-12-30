//! Decimal powers of two and ten, including exact cases and range decisions.
#![cfg(feature = "alloc")]

use num_bigint::BigUint;
use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;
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

#[test]
fn directed_mpfr() -> Test {
    let mut count = 0;
    for row in include_str!("certified_powers.txt").lines() {
        let mut fields = row.split_whitespace();
        let emin = fields.next().unwrap().parse()?;
        let emax = fields.next().unwrap().parse()?;
        let p = fields.next().unwrap().parse()?;
        let name = fields.next().unwrap();
        let f = match name {
            "exp2" => Context::exp2_certified,
            "exp10" => Context::exp10_certified,
            _ => return Err("unknown base".into()),
        };
        let x: Decimal = fields.next().unwrap().parse()?;
        let mut cx = Context::new(p)?
            .with_exponents(emin, emax)?
            .with_clamp(true);
        for mode in MODES {
            cx.rounding = mode;
            let (number, bits) = fields.next().unwrap().split_once(':').unwrap();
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
            let y = f(&mut cx, &x);
            assert_eq!(y.to_string(), number, "{name}({x}) {mode:?}");
            assert_eq!(cx.clear_status(), expected, "{name}({x}) {mode:?}");
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 880);
    Ok(())
}

#[test]
fn integer_powers_and_exact_construction_cutoffs() -> Test {
    for p in [1, 2, 7, 34] {
        let end = p as i32 + 1;
        for n in [
            -2 * end - 1,
            -2 * end,
            -2 * end + 1,
            -10,
            -7,
            -3,
            -2,
            -1,
            1,
            2,
            3,
            7,
            10,
            4 * end - 1,
            4 * end,
            4 * end + 1,
        ] {
            let x = Decimal::new(i128::from(n) * 100, 2);
            let exact2: Decimal = if n < 0 {
                let m = BigUint::from(5_u8).pow(n.unsigned_abs());
                format!("{m}e{n}").parse()?
            } else {
                Decimal::from(BigUint::from(1_u8) << n as usize)
            };
            for (op, exact) in [
                (
                    Context::exp2_certified as fn(&mut Context, &Decimal) -> Decimal,
                    exact2,
                ),
                (Context::exp10_certified, Decimal::new(1, -n)),
            ] {
                for (emin, emax) in [(-2, 3), (-150, 150)] {
                    for mode in MODES {
                        let mut cx = Context::new(p)?
                            .with_exponents(emin, emax)?
                            .with_clamp(true)
                            .with_rounding(mode);
                        let want = cx.round(&exact);
                        let flags = cx.clear_status();
                        let got = op(&mut cx, &x);
                        assert!(got.total_cmp(&want).is_eq(), "{n} {mode:?} {got} {want}");
                        assert_eq!(cx.status(), flags, "{n} {mode:?}");
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn exact_eighth_root_witnesses() -> Test {
    for (base, op) in [
        (
            2_u8,
            Context::exp2_certified as fn(&mut Context, &Decimal) -> Decimal,
        ),
        (10, Context::exp10_certified),
    ] {
        for i in [-7_i32, -3, -1, 1, 3, 7] {
            let x = Decimal::new(i128::from(i) * 125, 3);
            let scale = BigUint::from(10_u8).pow(800);
            let b = BigUint::from(base).pow(i.unsigned_abs());
            let scaled = if i < 0 { scale / b } else { scale * b };
            let lo = scaled.nth_root(8);
            let hi = &lo + 1_u8;
            assert!(lo.pow(8) <= scaled && scaled < hi.pow(8));
            let lower = format!("{lo}e-100").parse()?;
            let upper = format!("{hi}e-100").parse()?;
            for mode in MODES {
                let mut cx = Context::new(60)?.with_rounding(mode);
                let want = cx.round(&lower);
                let flags = cx.clear_status();
                assert!(want.total_cmp(&cx.round(&upper)).is_eq());
                assert_eq!(cx.clear_status(), flags);
                assert!(want.total_cmp(&op(&mut cx, &x)).is_eq());
                assert_eq!(cx.status(), flags);
            }
        }
    }
    Ok(())
}

#[test]
fn refinement_and_sticky_flags() -> Test {
    for (op, near) in [
        (
            Context::exp2_certified as fn(&mut Context, &Decimal) -> Decimal,
            "0.31614574229335624207272767239054752715762262478365971082551866666441645600059158812706733873",
        ),
        (
            Context::exp10_certified,
            "0.095169351431755145914049360557883529433576640809217777048809007746402182709849994186359243439",
        ),
    ] {
        let x: Decimal = near.parse()?;
        let mut cx = Context::new(3)?.with_traps(Status::INSUFFICIENT_STORAGE | Status::INEXACT);
        cx.raise(Status::OVERFLOW);
        assert_eq!(op(&mut cx, &x), Decimal::new(124, 2));
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert_eq!(
            cx.clear_status(),
            Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
        );
        let mut exact = Context::UNLIMITED;
        assert!(op(&mut exact, &Decimal::ONE).is_nan());
        assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
        // One working digit cannot separate the bounds at a huge
        // argument. Neither side may leak a tentative range condition.
        for n in [-1, 1] {
            let mut small = Context::new(1)?;
            let huge = Decimal::new(n * 10_000_000_000_000_000_005, 1);
            let z = op(&mut small, &huge);
            let range = if n < 0 {
                Status::UNDERFLOW
            } else {
                Status::OVERFLOW
            };
            if near.starts_with("0.3") {
                // 2^(±10^18) is within range.
                assert!(z.is_finite() && !z.is_zero());
                assert_eq!(small.status(), Status::INEXACT | Status::ROUNDED);
            } else {
                assert!(z.is_zero() || z.is_infinite());
                assert!(small.status().contains(range));
            }
        }
    }
    Ok(())
}

#[test]
fn exceptional_and_wide_arguments() -> Test {
    for op in [Context::exp2_certified, Context::exp10_certified] {
        let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
        for (arg, text) in [("-0", "1.00"), ("0", "1.00"), ("-Infinity", "0.00")] {
            assert_eq!(op(&mut cx, &arg.parse()?).to_string(), text);
            assert_eq!(cx.clear_status(), Status::CLAMPED);
        }
        assert_eq!(op(&mut cx, &Decimal::INFINITY), Decimal::INFINITY);
        assert_eq!(op(&mut cx, &"-NaN7".parse()?).to_string(), "-NaN7");
        assert_eq!(cx.status(), Status::EMPTY);
        assert_eq!(op(&mut cx, &"sNaN8".parse()?).to_string(), "NaN8");
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        let mut wide = Context::DEFAULT;
        let huge: Decimal = "1e999999999999999999".parse()?;
        assert_eq!(op(&mut wide, &huge), Decimal::INFINITY);
        assert_eq!(
            wide.clear_status(),
            Status::OVERFLOW | Status::ROUNDED | Status::INEXACT
        );
        assert!(op(&mut wide, &-huge).is_zero());
        assert_eq!(
            wide.clear_status(),
            Status::SUBNORMAL
                | Status::UNDERFLOW
                | Status::ROUNDED
                | Status::INEXACT
                | Status::CLAMPED
        );
        let long = format!("0.5{}1", "0".repeat(10_000)).parse()?;
        let got = op(&mut wide, &long);
        assert!(got.is_finite());
        assert_eq!(got, op(&mut wide, &Decimal::new(5, 1)));
        let tiny: Decimal = "-1e-999999999999999999".parse()?;
        wide.rounding = Rounding::Floor;
        assert_eq!(op(&mut wide, &tiny).to_string(), "0.9999999999999999");
    }
    let mut cx = Context::DEFAULT;
    for (n, adjusted) in [(1, 301029995663981195), (-1, -301029995663981196)] {
        let y = cx.exp2_certified(&Decimal::new(n, -18));
        assert_eq!(y.adjusted(), adjusted);
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    let x = "999999999999999999.5".parse()?;
    let y = cx.exp10_certified(&x);
    assert_eq!(y.adjusted(), numkit::MAX_EXPONENT);
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}
