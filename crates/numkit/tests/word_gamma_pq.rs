//! Incomplete gamma P and Q on BID and DPD words against Arb.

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
fn lower_and_upper_tails() -> Test {
    let mut count = 0;
    for line in include_str!("word_gamma_pq.txt").lines() {
        let mut fields = line.split_whitespace();
        let p = fields.next().ok_or("precision")?.parse::<usize>()?;
        let shape = fields.next().ok_or("shape")?;
        let argument = fields.next().ok_or("argument")?;
        for upper in [false, true] {
            for mode in MODES {
                let (want, mask) = fields
                    .next()
                    .ok_or("result")?
                    .split_once(':')
                    .ok_or("status")?;
                let inexact = Status::INEXACT | Status::ROUNDED;
                let tiny = inexact | Status::SUBNORMAL | Status::UNDERFLOW;
                let flags = match mask {
                    "288" => inexact,
                    "1824" => tiny,
                    "1825" => tiny | Status::CLAMPED,
                    _ => return Err("unexpected fixture status".into()),
                };
                macro_rules! check {
                    ($bid:ty,$dpd:ty) => {{
                        let a = shape.parse::<$bid>()?;
                        let x = argument.parse::<$bid>()?;
                        let (v, f) = if upper {
                            a.gamma_q_round(x, mode)
                        } else {
                            a.gamma_p_round(x, mode)
                        };
                        let mut cx = InterchangeContext::new(mode);
                        let d = shape.parse::<$dpd>()?;
                        let w = if upper {
                            cx.gamma_q(d, x)
                        } else {
                            cx.gamma_p(d, x)
                        };
                        for pair in [(v.to_string(), f), (w.to_string(), cx.status())] {
                            assert_eq!(
                                pair,
                                (want.to_string(), flags),
                                "p={p}, a={shape}, x={argument}, upper={upper}, {mode:?}"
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
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 10600);
    Ok(())
}

#[test]
fn tiny_integer_shape_ignores_trailing_zeros() -> Test {
    let a = "3".parse::<Bid256>()?;
    let short = "3E-200".parse::<Bid256>()?;
    let padded = format!("3{}E-250", "0".repeat(50)).parse::<Bid256>()?;
    assert_eq!(short, padded);
    assert_ne!(short.to_bits(), padded.to_bits());
    // P lies just below x³/6, with relative loss less than x.
    let y = "4.5E-600".parse::<Bid256>()?;
    let flags = Status::INEXACT | Status::ROUNDED;
    for mode in MODES {
        let down = matches!(
            mode,
            Rounding::Floor | Rounding::Down | Rounding::ZeroFiveUp
        );
        let p = if down { y.next_down() } else { y };
        let q = if down {
            Bid256::ONE.next_down()
        } else {
            Bid256::ONE
        };
        for x in [short, padded] {
            assert_eq!(a.gamma_p_round(x, mode), (p, flags), "{x}, {mode:?}");
            assert_eq!(a.gamma_q_round(x, mode), (q, flags), "{x}, {mode:?}");
            let (d, t) = (Dpd256::from(a), Dpd256::from(x));
            assert_eq!(d.gamma_p_round(t, mode), (Dpd256::from(p), flags));
            assert_eq!(d.gamma_q_round(t, mode), (Dpd256::from(q), flags));
        }
    }
    Ok(())
}

#[test]
fn endpoints_and_invalid_arguments() -> Test {
    const ONE: Bid64 = Bid64::ONE.gamma_q(Bid64::ZERO);
    const ZERO: Bid64 = Bid64::ONE.gamma_p(Bid64::ZERO);
    assert_eq!((ONE, ZERO), (Bid64::ONE, Bid64::ZERO));
    let invalid = Status::INVALID_OPERATION;
    let empty = Status::EMPTY;
    let limit = Status::INSUFFICIENT_STORAGE;
    for (shape, argument, p, q, flags) in [
        ("0", "0", "NaN", "NaN", invalid),
        ("-0", "Infinity", "NaN", "NaN", invalid),
        ("1", "-0.00", "0", "1", empty),
        ("1e-398", "0", "0", "1", empty),
        ("1e384", "Infinity", "1", "0", empty),
        ("Infinity", "1", "NaN", "NaN", invalid),
        ("-0.5", "1", "NaN", "NaN", invalid),
        ("1", "-1", "NaN", "NaN", invalid),
        ("1", "-Infinity", "NaN", "NaN", invalid),
        ("1", "-sNaN8", "-NaN8", "-NaN8", invalid),
        ("NaN5", "sNaN7", "NaN7", "NaN7", invalid),
        ("NaN5", "NaN7", "NaN5", "NaN5", empty),
        ("256.0000000000001", "1", "NaN", "NaN", limit),
        ("9.999999999999999e-17", "1", "NaN", "NaN", limit),
        ("1e-398", "1", "NaN", "NaN", limit),
        ("1e384", "1", "NaN", "NaN", limit),
    ] {
        let a = shape.parse::<Bid64>()?;
        let x = argument.parse::<Dpd64>()?;
        let mut cx = InterchangeContext::new(Rounding::Floor);
        cx.traps = invalid | limit;
        let v = cx.gamma_p(a, x);
        let w = cx.gamma_q(a, x);
        assert_eq!(
            (v.to_string(), w.to_string(), cx.status()),
            (p.to_string(), q.to_string(), flags),
            "{shape}, {argument}"
        );
        assert_eq!(cx.check(), if flags == empty { Ok(()) } else { Err(flags) });
    }
    Ok(())
}
