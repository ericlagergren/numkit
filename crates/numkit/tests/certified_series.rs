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

fn expected(field: &str) -> core::result::Result<(Decimal, Status), Box<dyn std::error::Error>> {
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
            let (want, flags) = &references[usize::from(index - b'0')];
            let mut cx = context.with_rounding(mode);
            let result = match op {
                "log" => cx.ln_certified(&x),
                "log10" => cx.log10_certified(&x),
                "log1p" => cx.ln_1p_certified(&x),
                "atan" => cx.atan_certified(&x),
                _ => panic!("unknown operation {op}"),
            };
            assert!(
                result.total_cmp(want).is_eq(),
                "{op} at precision {p} with {mode:?} for {x}: got {result}, expected {want}"
            );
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
    check(include_str!("series_odd.txt"), 5)
}

#[test]
fn dense_and_cancelling_logs() -> Result {
    check(include_str!("series_log.txt"), 5)
}
