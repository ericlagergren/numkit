//! Compound increments from exact powers and directed MPFR bounds.

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, InterchangeContext,
    Rounding, Status,
};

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
fn powers_ratios_and_mpfr() -> Test {
    let mut count = 0;
    for line in include_str!("word_increment.txt").lines() {
        let mut fields = line.split_whitespace();
        let p = fields.next().ok_or("precision")?.parse::<usize>()?;
        let input = fields.next().ok_or("rate")?;
        let n = fields.next().ok_or("count")?.parse::<i32>()?;
        for mode in MODES {
            let (want, mask) = fields
                .next()
                .ok_or("result")?
                .split_once(':')
                .ok_or("status")?;
            let inexact = Status::INEXACT | Status::ROUNDED;
            let flags = match mask {
                "0" => Status::EMPTY,
                "256" => Status::ROUNDED,
                "288" => inexact,
                "416" => inexact | Status::OVERFLOW,
                _ => return Err("unexpected fixture status".into()),
            };
            macro_rules! check {
                ($a:ty,$b:ty) => {{
                    let (x, f) = input.parse::<$a>()?.compound_m1_round(n, mode);
                    let mut cx = InterchangeContext::new(mode);
                    let y = cx.compound_m1(input.parse::<$b>()?, n);
                    for pair in [(x.to_string(), f), (y.to_string(), cx.status())] {
                        assert_eq!(
                            pair,
                            (want.to_string(), flags),
                            "p={p}, {input}, {n}, {mode:?}"
                        );
                        count += 1;
                    }
                }};
            }
            match p {
                7 => check!(Bid32, Dpd32),
                16 => check!(Bid64, Dpd64),
                25 => check!(Bid96, Dpd96),
                34 => check!(Bid128, Dpd128),
                70 => check!(Bid256, Dpd256),
                _ => return Err("unexpected precision".into()),
            }
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 2500);
    Ok(())
}

#[test]
fn const_preferred_exponents_and_domain() -> Test {
    const TEN: Bid64 = Bid64::ONE.compound_m1(10);
    assert_eq!(TEN, "1023".parse()?);
    for (x, n, expected, status) in [
        ("3E+21", 1, "3E+21", Status::EMPTY),
        ("3.000", 1, "3.000", Status::EMPTY),
        ("3.000", 2, "15.000000", Status::EMPTY),
        ("3.000", -2, "-0.9375", Status::EMPTY),
        ("-0.000", 0, "0", Status::EMPTY),
        ("-0.000", 1, "-0", Status::EMPTY),
        ("-0.000", -1, "0", Status::EMPTY),
        ("0.00", i32::MIN, "-0", Status::EMPTY),
        ("-1.00", -1, "Infinity", Status::DIVISION_BY_ZERO),
        ("-1", 2, "-1", Status::EMPTY),
        ("-1.0001", 0, "NaN", Status::INVALID_OPERATION),
        ("-Infinity", 0, "NaN", Status::INVALID_OPERATION),
        ("Infinity", i32::MIN, "-1", Status::EMPTY),
        ("Infinity", i32::MAX, "Infinity", Status::EMPTY),
        ("NaN8", 0, "0", Status::EMPTY),
        ("NaN8", 2, "NaN8", Status::EMPTY),
        ("-sNaN7", 0, "-NaN7", Status::INVALID_OPERATION),
    ] {
        let (z, flags) = x.parse::<Dpd128>()?.compound_m1_round(n, Rounding::Floor);
        assert_eq!(z.to_string(), expected, "{x} {n}");
        assert_eq!(flags, status);
    }
    let mut cx = InterchangeContext::new(Rounding::Down);
    cx.traps = Status::DIVISION_BY_ZERO;
    assert_eq!(
        cx.checked(|c| c.compound_m1(-Bid32::ONE, -2)),
        Err(Status::DIVISION_BY_ZERO)
    );
    Ok(())
}

#[test]
fn tiny_increments_keep_the_strict_side() -> Test {
    let tiny = Bid256::MIN_POSITIVE_SUBNORMAL;
    let two = tiny.const_add(tiny);
    let below = "-5E-96".parse::<Dpd32>()?;
    let normal = Dpd32::MIN_POSITIVE;
    let flags = Status::INEXACT | Status::ROUNDED | Status::UNDERFLOW | Status::SUBNORMAL;
    for mode in MODES {
        let up = matches!(mode, Rounding::Up | Rounding::Ceiling);
        let towards_zero = matches!(
            mode,
            Rounding::Down | Rounding::Ceiling | Rounding::ZeroFiveUp
        );
        assert_eq!(
            tiny.compound_m1_round(2, mode),
            (if up { two.next_up() } else { two }, flags)
        );
        assert_eq!(
            (-tiny).compound_m1_round(2, mode),
            (if towards_zero { -tiny } else { -two }, flags)
        );
        assert_eq!(
            below.compound_m1_round(2, mode),
            (
                if towards_zero {
                    -normal.next_down()
                } else {
                    -normal
                },
                flags
            )
        );
        let (z, status) = tiny.compound_m1_round(-1, mode);
        assert!(z.is_sign_negative());
        if matches!(mode, Rounding::Down | Rounding::Ceiling) {
            assert!(z.is_zero());
            assert_eq!(status, flags | Status::CLAMPED);
        } else {
            assert_eq!((z, status), (-tiny, flags));
        }
    }
    Ok(())
}

#[test]
fn extreme_periods_and_exponents() -> Test {
    let high = Dpd256::MAX;
    let rate = "-0.9999".parse::<Dpd256>()?;
    let inexact = Status::INEXACT | Status::ROUNDED;
    for mode in MODES {
        let overflow = match mode {
            Rounding::Down | Rounding::Floor | Rounding::ZeroFiveUp => high,
            _ => Dpd256::INFINITY,
        };
        let near = match mode {
            Rounding::Down | Rounding::Ceiling | Rounding::ZeroFiveUp => -Dpd256::ONE.next_down(),
            _ => -Dpd256::ONE,
        };
        for (x, n) in [(high, i32::MAX), (rate, i32::MIN)] {
            assert_eq!(
                x.compound_m1_round(n, mode),
                (overflow, inexact | Status::OVERFLOW)
            );
        }
        for (x, n) in [(high, -1), (high, i32::MIN), (rate, i32::MAX)] {
            assert_eq!(x.compound_m1_round(n, mode), (near, inexact));
        }
    }
    Ok(())
}

#[test]
fn exact_decades_retain_the_side_of_one_less() -> Test {
    macro_rules! check {
        ($t:ty,$rate:literal,$n:expr,$e:expr) => {{
            let x: $t = $rate.parse()?;
            let power: $t = format!("1E{}", $e).parse()?;
            let down = power.next_down();
            let up = down.next_up();
            for mode in MODES {
                let expected = match mode {
                    Rounding::Down | Rounding::Floor | Rounding::ZeroFiveUp => down,
                    _ => up,
                };
                let (z, flags) = x.compound_m1_round($n, mode);
                assert_eq!(z.to_bits(), expected.to_bits(), "{x}, {mode:?}");
                assert_eq!(flags, Status::INEXACT | Status::ROUNDED);
            }
        }};
    }
    check!(Bid64, "-0.9999999999999999", -12, 192);
    check!(Dpd64, "9999999999999999", 12, 192);
    check!(Bid256, "-0.9", -65_537, 65_537);
    check!(Dpd256, "9", 1_572_864, 1_572_864);
    Ok(())
}
