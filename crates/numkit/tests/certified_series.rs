//! Independent directed MPFR references. Regenerate with tools/certified_series_vectors.py.
#![cfg(test)]
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

type Result = core::result::Result<(), Box<dyn std::error::Error>>;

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

fn component(field: &str) -> core::result::Result<(Decimal, Status), Box<dyn std::error::Error>> {
    let (value, flags) = field.split_once(':').ok_or("missing status field")?;
    let mut mask = flags.parse::<u16>()?;
    let mut status = Status::EMPTY;
    for (bit, flag) in [
        (0, Status::CLAMPED),
        (5, Status::INEXACT),
        (7, Status::OVERFLOW),
        (8, Status::ROUNDED),
        (9, Status::SUBNORMAL),
        (10, Status::UNDERFLOW),
    ] {
        if mask & (1 << bit) != 0 {
            status |= flag;
            mask &= !(1 << bit);
        }
    }
    assert_eq!(mask, 0, "unrecognized reference condition");
    Ok((value.parse()?, status))
}

fn expected(
    field: &str,
) -> core::result::Result<(Decimal, Option<Decimal>, Status), Box<dyn std::error::Error>> {
    if let Some((sine, cosine)) = field.split_once(',') {
        let (sin, sin_flags) = component(sine)?;
        let (cos, cos_flags) = component(cosine)?;
        Ok((sin, Some(cos), sin_flags | cos_flags))
    } else {
        let (value, flags) = component(field)?;
        Ok((value, None, flags))
    }
}

fn check(data: &str, count: usize) -> Result {
    assert_eq!(data.lines().count(), count, "fixture row count");
    for row in data.lines() {
        let mut fields = row.split_whitespace();
        let p = fields.next().ok_or("missing precision")?.parse()?;
        let emax: i64 = fields.next().ok_or("missing Emax")?.parse()?;
        let op = fields.next().ok_or("missing operation")?;
        let x: Decimal = fields.next().ok_or("missing operand")?.parse()?;
        let indices = fields.next().ok_or("missing mode mapping")?;
        assert_eq!(indices.len(), MODES.len());
        let references = fields
            .map(expected)
            .collect::<core::result::Result<Vec<_>, _>>()?;
        let context = Context::new(p)?.with_exponents(1 - emax, emax)?;
        for (index, mode) in indices.bytes().zip(MODES) {
            let (want, want_second, flags) = &references[usize::from(index - b'0')];
            let mut cx = context.with_rounding(mode);
            let (result, second) = match op {
                "sin_cos" => {
                    let (s, c) = cx.sin_cos_certified(&x);
                    (s, Some(c))
                }
                "log" => (cx.ln_certified(&x), None),
                "log10" => (cx.log10_certified(&x), None),
                "log1p" => (cx.ln_1p_certified(&x), None),
                "atan" => (cx.atan_certified(&x), None),
                "atan2/-1" => (cx.atan2_certified(&x, &-Decimal::ONE), None),
                "erf" => (cx.erf_certified(&x), None),
                "erfc" => (cx.erfc_certified(&x), None),
                _ => panic!("unknown operation {op}"),
            };
            assert!(
                result.total_cmp(want).is_eq(),
                "{op} at precision {p} with {mode:?} for {x}: got {result}, expected {want}"
            );
            if let Some(want) = want_second {
                let actual = second.expect("missing cosine");
                assert!(
                    actual.total_cmp(want).is_eq(),
                    "cos at precision {p} with {mode:?} for {x}: got {actual}, expected {want}"
                );
            } else {
                assert!(second.is_none());
            }
            assert_eq!(
                cx.status(),
                *flags,
                "{op} at precision {p} with {mode:?} for {x}"
            );
        }
    }
    Ok(())
}

#[test]
fn odd_rational_series() -> Result {
    check(include_str!("series_odd.txt"), 6)
}

#[test]
fn dense_and_cancelling_logs() -> Result {
    check(include_str!("series_log.txt"), 5)
}

#[test]
fn joint_sine_cosine() -> Result {
    check(include_str!("series_trig.txt"), 4)
}

#[test]
fn dense_arctangents() -> Result {
    check(include_str!("series_atan.txt"), 4)
}

#[test]
fn gaussian_series() -> Result {
    check(include_str!("series_gaussian.txt"), 7)
}
