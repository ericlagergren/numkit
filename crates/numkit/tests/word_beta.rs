//! Lower and upper beta tails on interchange words against Arb and rational integrals.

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
    for line in include_str!("word_beta.txt").lines() {
        let mut fields = line.split_whitespace();
        let p = fields.next().ok_or("precision")?.parse::<usize>()?;
        let argument = fields.next().ok_or("argument")?;
        let first = fields.next().ok_or("shape a")?;
        let second = fields.next().ok_or("shape b")?;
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
                    "0" => Status::EMPTY,
                    "288" => inexact,
                    "1824" => tiny,
                    "1825" => tiny | Status::CLAMPED,
                    _ => return Err("unexpected fixture status".into()),
                };
                macro_rules! check {
                    ($bid:ty, $dpd:ty) => {{
                        let x = argument.parse::<$bid>()?;
                        let a = first.parse::<$bid>()?;
                        let b = second.parse::<$bid>()?;
                        let (v, f) = if upper {
                            x.regularized_beta_complement_round(a, b, mode)
                        } else {
                            x.regularized_beta_round(a, b, mode)
                        };
                        let mut cx = InterchangeContext::new(mode);
                        let t = argument.parse::<$dpd>()?;
                        let w = if upper {
                            cx.regularized_beta_complement(t, a, b)
                        } else {
                            cx.regularized_beta(t, a, b)
                        };
                        for pair in [(v.to_string(), f), (w.to_string(), cx.status())] {
                            assert_eq!(
                                pair, (want.to_string(), flags),
                                "p={p}, x={argument}, a={first}, b={second}, upper={upper}, {mode:?}"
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
    assert_eq!(count, 6600);
    Ok(())
}

#[test]
fn exact_quanta_endpoints_and_limits() -> Test {
    const ONE: Bid64 = Bid64::ZERO.regularized_beta_complement(Bid64::ONE, Bid64::ONE);
    const ZERO: Bid64 = Bid64::ZERO.regularized_beta(Bid64::ONE, Bid64::ONE);
    assert_eq!((ONE, ZERO), (Bid64::ONE, Bid64::ZERO));
    let invalid = Status::INVALID_OPERATION;
    let empty = Status::EMPTY;
    let limit = Status::INSUFFICIENT_STORAGE;
    for (x, a, b, p, q, flags) in [
        ("-0.00", "1e-398", "1e384", "0", "1", empty),
        ("1.000", "1e384", "1e-398", "1", "0", empty),
        ("0.5", "1e384", "1e384", "0.5", "0.5", empty),
        ("0.2500", "1.00", "1.0", "0.2500", "0.7500", empty),
        ("0.2500", "0.5", "1", "0.50", "0.50", empty),
        ("0.75000", "1", "0.5", "0.500", "0.500", empty),
        ("0.2500", "1", "2", "0.4375", "0.5625", empty),
        ("0.5", "0", "1", "NaN", "NaN", invalid),
        ("-0", "-0", "1", "NaN", "NaN", invalid),
        ("Infinity", "1", "1", "NaN", "NaN", invalid),
        ("1", "1", "Infinity", "NaN", "NaN", invalid),
        ("0", "-0.5", "1", "NaN", "NaN", invalid),
        ("-0.1", "1", "1", "NaN", "NaN", invalid),
        ("1.01", "1", "1", "NaN", "NaN", invalid),
        ("1", "NaN6", "-sNaN8", "-NaN8", "-NaN8", invalid),
        ("NaN5", "sNaN7", "sNaN8", "NaN7", "NaN7", invalid),
        ("NaN5", "NaN7", "NaN8", "NaN5", "NaN5", empty),
        ("0.5", "64.00000000000001", "1", "NaN", "NaN", limit),
        ("0.5", "1", "9.999999999999999e-17", "NaN", "NaN", limit),
        // I_(1/16)(1/4,1) = 1/2 is outside the recognized exact paths.
        ("0.0625", "0.25", "1", "NaN", "NaN", limit),
    ] {
        let x = x.parse::<Bid64>()?;
        let a = a.parse::<Dpd64>()?;
        let b = b.parse::<Bid64>()?;
        let mut cx = InterchangeContext::new(Rounding::Floor);
        cx.traps = invalid | limit;
        let v = cx.regularized_beta(x, a, b);
        let w = cx.regularized_beta_complement(x, a, b);
        assert_eq!(
            (v.to_string(), w.to_string(), cx.status()),
            (p.to_string(), q.to_string(), flags),
            "{x}, {a}, {b}"
        );
        assert_eq!(cx.check(), if flags == empty { Ok(()) } else { Err(flags) });
    }
    Ok(())
}

#[test]
fn tiny_uniform_and_exact_square_complements() -> Test {
    let one = Bid64::ONE;
    let half = "0.5".parse::<Bid64>()?;
    let tiny = "1e-398".parse::<Bid64>()?;
    let root = "1e-199".parse::<Bid64>()?;
    for mode in MODES {
        assert_eq!(
            tiny.regularized_beta_round(one, one, mode),
            (tiny, Status::SUBNORMAL)
        );
        assert_eq!(
            tiny.regularized_beta_round(half, one, mode),
            (root, Status::EMPTY)
        );
        for a in [one, half] {
            let (q, flags) = tiny.regularized_beta_complement_round(a, one, mode);
            let expected = if matches!(
                mode,
                Rounding::Floor | Rounding::Down | Rounding::ZeroFiveUp
            ) {
                "0.9999999999999999"
            } else {
                "1.000000000000000"
            };
            assert_eq!(q.to_string(), expected);
            assert_eq!(flags, Status::INEXACT | Status::ROUNDED);
        }
    }
    Ok(())
}
