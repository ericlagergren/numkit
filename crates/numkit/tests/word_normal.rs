//! Standard normal and error functions against directed MPFR.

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
fn directed_mpfr_and_reflection() -> Test {
    let mut count = 0;
    for line in include_str!("word_normal.txt")
        .lines()
        .chain(include_str!("word_erf.txt").lines())
        .chain(include_str!("word_gaussian_inverse.txt").lines())
    {
        let mut fields = line.split_whitespace();
        let p = fields.next().ok_or("precision")?.parse::<usize>()?;
        let op = fields.next().ok_or("operation")?;
        let input = fields.next().ok_or("argument")?;
        for mode in MODES {
            let (want, mask) = fields
                .next()
                .ok_or("result")?
                .split_once(':')
                .ok_or("status")?;
            let inexact = Status::INEXACT | Status::ROUNDED;
            let flags = match mask {
                "1824" => inexact | Status::UNDERFLOW | Status::SUBNORMAL,
                "1825" => inexact | Status::UNDERFLOW | Status::SUBNORMAL | Status::CLAMPED,
                "288" => inexact,
                _ => return Err("unexpected fixture status".into()),
            };
            macro_rules! check {
                ($a:ty,$b:ty) => {{
                    let a = input.parse::<$a>()?;
                    let b = input.parse::<$b>()?;
                    let mut cx = InterchangeContext::new(mode);
                    let ((x, f), y) = match op {
                        "cdf" => (a.normal_cdf_round(mode), cx.normal_sf(-b)),
                        "sf" => (a.normal_sf_round(mode), cx.normal_cdf(-b)),
                        "pdf" => (a.normal_pdf_round(mode), cx.normal_pdf(-b)),
                        "erf" => (a.erf_round(mode), cx.erf(b)),
                        "erfc" => (a.erfc_round(mode), cx.erfc(b)),
                        "normal_inv" => (a.normal_inv_round(mode), cx.normal_inv(b)),
                        "erf_inv" => (a.erf_inv_round(mode), cx.erf_inv(b)),
                        "erfc_inv" => (a.erfc_inv_round(mode), cx.erfc_inv(b)),
                        _ => return Err("unknown operation".into()),
                    };
                    for pair in [(x.to_string(), f), (y.to_string(), cx.status())] {
                        assert_eq!(
                            pair,
                            (want.to_string(), flags),
                            "p={p}, {op}({input}), {mode:?}"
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
    assert_eq!(count, 14400);
    Ok(())
}

#[test]
fn exact_probabilities_density_and_special_values() -> Test {
    const HALF: (Bid32, Status) = Bid32::ZERO.normal_cdf_round(Rounding::Down);
    const PEAK: (Bid32, Status) = Bid32::ZERO.normal_pdf_round(Rounding::HalfEven);
    assert_eq!(HALF, ("0.5".parse()?, Status::EMPTY));
    assert_eq!(
        PEAK,
        ("0.3989423".parse()?, Status::INEXACT | Status::ROUNDED)
    );
    for (input, cdf, sf, pdf) in [
        ("Infinity", "1", "0", "0"),
        ("-Infinity", "0", "1", "0"),
        ("NaN7", "NaN7", "NaN7", "NaN7"),
        ("-sNaN5", "-NaN5", "-NaN5", "-NaN5"),
    ] {
        let x = input.parse::<Bid32>()?;
        let mut cx = InterchangeContext::default();
        for (y, expected) in [
            (cx.normal_cdf(x), cdf),
            (cx.normal_sf(x), sf),
            (cx.normal_pdf(x), pdf),
        ] {
            assert_eq!(y.to_string(), expected);
        }
        let status = if input == "-sNaN5" {
            Status::INVALID_OPERATION
        } else {
            Status::EMPTY
        };
        assert_eq!(cx.status(), status);
    }
    for input in ["0E+90", "-0E-101"] {
        let x = input.parse::<Bid32>()?;
        assert_eq!(x.normal_sf_round(Rounding::Up), HALF);
        assert_eq!(x.normal_cdf_round(Rounding::Down), HALF);
        assert_eq!(x.normal_pdf_round(Rounding::HalfEven), PEAK);
    }
    Ok(())
}

#[test]
fn tiny_and_huge_inputs_preserve_strict_sides() -> Test {
    let high = Dpd256::MAX;
    let half = "0.5".parse::<Dpd256>()?;
    let tiny = Dpd256::MIN_POSITIVE_SUBNORMAL;
    let one = Dpd256::ONE;
    let rounded = Status::INEXACT | Status::ROUNDED;
    for mode in MODES {
        let up = matches!(
            mode,
            Rounding::Up | Rounding::Ceiling | Rounding::ZeroFiveUp
        );
        let down = matches!(
            mode,
            Rounding::Down | Rounding::Floor | Rounding::ZeroFiveUp
        );
        assert_eq!(
            tiny.normal_cdf_round(mode),
            (if up { half.next_up() } else { half }, rounded)
        );
        assert_eq!(
            tiny.normal_sf_round(mode),
            (if down { half.next_down() } else { half }, rounded)
        );
        assert_eq!(
            tiny.normal_pdf_round(mode),
            Dpd256::ZERO.normal_pdf_round(mode)
        );
        let near = (if down { one.next_down() } else { one }, rounded);
        assert_eq!(high.normal_cdf_round(mode), near);
        assert_eq!((-high).normal_sf_round(mode), near);
        let under = rounded | Status::SUBNORMAL | Status::UNDERFLOW;
        for (z, f) in [
            high.normal_sf_round(mode),
            (-high).normal_cdf_round(mode),
            high.normal_pdf_round(mode),
        ] {
            if up {
                assert_eq!((z, f), (tiny, under));
            } else {
                assert!(z.is_zero() && !z.is_sign_negative());
                assert_eq!(f, under | Status::CLAMPED);
            }
        }
    }
    Ok(())
}

#[test]
fn retain_direct_tail_and_trap_flags() -> Test {
    let x = "20".parse::<Bid64>()?;
    let mut cx = InterchangeContext::default();
    cx.traps = Status::INEXACT;
    assert_eq!(cx.normal_cdf(x), Bid64::ONE);
    assert_eq!(cx.normal_sf(x).to_string(), "2.753624118606234E-89");
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
    Ok(())
}

#[test]
fn exact_special_values_and_nan_diagnostics() -> Test {
    const ZERO: (Bid32, Status) = Bid32::ZERO.erf_round(Rounding::HalfEven);
    const ONE: (Bid32, Status) = Bid32::ZERO.erfc_round(Rounding::Down);
    assert_eq!(ZERO, (Bid32::ZERO, Status::EMPTY));
    assert_eq!(ONE, (Bid32::ONE, Status::EMPTY));
    for (input, erf, erfc, flags) in [
        ("-0E-101", "-0E-101", "1", Status::EMPTY),
        ("0E+90", "0E+90", "1", Status::EMPTY),
        ("Infinity", "1", "0", Status::EMPTY),
        ("-Infinity", "-1", "2", Status::EMPTY),
        ("NaN7", "NaN7", "NaN7", Status::EMPTY),
        ("-sNaN5", "-NaN5", "-NaN5", Status::INVALID_OPERATION),
    ] {
        let x = input.parse::<Bid32>()?;
        let mut cx = InterchangeContext::default();
        assert_eq!(cx.erf(x).to_string(), erf);
        assert_eq!(cx.clear_status(), flags);
        assert_eq!(cx.erfc(x).to_string(), erfc);
        assert_eq!(cx.clear_status(), flags);
    }
    Ok(())
}

#[test]
fn tiny_complement_and_strict_large_limits() -> Test {
    let high = Dpd256::MAX;
    let tiny = Dpd256::MIN_POSITIVE_SUBNORMAL;
    let one = Dpd256::ONE;
    let two = "2".parse::<Dpd256>()?;
    let rounded = Status::INEXACT | Status::ROUNDED;
    for mode in MODES {
        let up = matches!(
            mode,
            Rounding::Up | Rounding::Ceiling | Rounding::ZeroFiveUp
        );
        let down = matches!(
            mode,
            Rounding::Down | Rounding::Floor | Rounding::ZeroFiveUp
        );
        let from_below = (if down { one.next_down() } else { one }, rounded);
        assert_eq!(tiny.erfc_round(mode), from_below);
        assert_eq!(
            (-tiny).erfc_round(mode),
            (if up { one.next_up() } else { one }, rounded)
        );
        assert_eq!(high.erf_round(mode), from_below);
        let toward = matches!(
            mode,
            Rounding::Down | Rounding::Ceiling | Rounding::ZeroFiveUp
        );
        assert_eq!(
            (-high).erf_round(mode),
            (if toward { -one.next_down() } else { -one }, rounded)
        );
        assert_eq!(
            (-high).erfc_round(mode),
            (if down { two.next_down() } else { two }, rounded)
        );
        let under = rounded | Status::SUBNORMAL | Status::UNDERFLOW;
        let (z, f) = high.erfc_round(mode);
        if up {
            assert_eq!((z, f), (tiny, under));
        } else {
            assert!(z.is_zero() && !z.is_sign_negative());
            assert_eq!(f, under | Status::CLAMPED);
        }
    }
    Ok(())
}

#[test]
fn erfc_uses_the_positive_tail_when_erf_rounds_to_one() -> Test {
    let x = "10".parse::<Bid64>()?;
    let mut cx = InterchangeContext::default();
    cx.traps = Status::INEXACT;
    assert_eq!(cx.erf(x), Bid64::ONE);
    assert_eq!(cx.erfc(x).to_string(), "2.088487583762545E-45");
    assert_eq!(cx.check(), Err(Status::INEXACT));
    Ok(())
}

#[test]
fn inverse_centers_poles_and_domains() -> Test {
    const EXACT: (Bid64, Status) = Bid64::ONE.erfc_inv_round(Rounding::Down);
    assert_eq!(EXACT, (Bid64::ZERO, Status::EMPTY));
    let pole = Status::DIVISION_BY_ZERO;
    let invalid = Status::INVALID_OPERATION;
    let ok = Status::EMPTY;
    for (op, input, expected, flags) in [
        ("normal", "0.500000", "0", ok),
        ("normal", "-0.00", "-Infinity", pole),
        ("normal", "0", "-Infinity", pole),
        ("normal", "1.000", "Infinity", pole),
        ("normal", "-1E-398", "NaN", invalid),
        ("normal", "1.000000000000001", "NaN", invalid),
        ("erf", "-0E-398", "-0E-398", ok),
        ("erf", "0E+369", "0E+369", ok),
        ("erf", "-1.0", "-Infinity", pole),
        ("erf", "1", "Infinity", pole),
        ("erf", "1.000000000000001", "NaN", invalid),
        ("erf", "-1.000000000000001", "NaN", invalid),
        ("erfc", "1.000000", "0", ok),
        ("erfc", "-0.00", "Infinity", pole),
        ("erfc", "2", "-Infinity", pole),
        ("erfc", "-1E-398", "NaN", invalid),
        ("erfc", "2.000000000000001", "NaN", invalid),
    ] {
        let x = input.parse::<Bid64>()?;
        let mut cx = InterchangeContext::new(Rounding::Floor);
        cx.traps = pole | invalid;
        let z = match op {
            "normal" => cx.normal_inv(x),
            "erf" => cx.erf_inv(x),
            _ => cx.erfc_inv(x),
        };
        assert_eq!(
            (z.to_string(), cx.status()),
            (expected.to_string(), flags),
            "{op}({input})"
        );
        assert_eq!(cx.check(), if flags == ok { Ok(()) } else { Err(flags) });
    }
    for (input, expected, flags) in [
        ("-sNaN3", "-NaN3", invalid),
        ("NaN8", "NaN8", ok),
        ("Infinity", "NaN", invalid),
        ("-Infinity", "NaN", invalid),
    ] {
        let x = input.parse::<Dpd64>()?;
        let mode = Rounding::Down;
        for (z, f) in [
            x.normal_inv_round(mode),
            x.erf_inv_round(mode),
            x.erfc_inv_round(mode),
        ] {
            assert_eq!((z.to_string(), f), (expected.to_string(), flags));
        }
    }
    Ok(())
}
