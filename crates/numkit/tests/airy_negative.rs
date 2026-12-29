//! Real Airy phases, signed cancellation and unresolved reductions.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, MAX_EXPONENT, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfDown,
    Rounding::HalfUp,
    Rounding::HalfFloor,
    Rounding::HalfCeiling,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::Down,
    Rounding::Up,
    Rounding::ZeroFiveUp,
];

#[test]
fn independent_negative_airy_enclosures() -> Test {
    let mut count = 0;
    for row in include_str!("airy_negative.txt").lines() {
        let [text, al, ah, bl, bh]: [&str; 5] = row
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "bad row")?;
        let x: Decimal = text.parse()?;
        for (bi, lower, upper) in [(false, al, ah), (true, bl, bh)] {
            let lo: Decimal = lower.parse()?;
            let hi: Decimal = upper.parse()?;
            let check = |mut c: Context| {
                let mut oracle = c;
                let want = oracle.round(&lo);
                let flags = oracle.clear_status();
                assert!(want.total_cmp(&oracle.round(&hi)).is_eq());
                assert_eq!(flags, oracle.status());
                let got = if bi { c.airy_bi(&x) } else { c.airy_ai(&x) };
                assert!(
                    got.total_cmp(&want).is_eq(),
                    "{x} bi={bi}, {c:?}, got {got}, wanted {want}"
                );
                assert_eq!(c.status(), flags);
                assert_eq!(flags, Status::ROUNDED | Status::INEXACT);
            };
            let modes: &[Rounding] = if matches!(text, "-256" | "-67108864") {
                &MODES
            } else {
                &[Rounding::Floor, Rounding::Ceiling]
            };
            for &mode in modes {
                check(Context::new(66)?.with_rounding(mode));
            }
            match text {
                // At −33 the least term is too large for 160 digits.
                "-33" => check(Context::new(160)?),
                "-256" => check(Context::new(512)?),
                _ => (),
            }
            count += 1;
        }
    }
    assert_eq!(count, 24);
    Ok(())
}

#[test]
fn sparse_phase_and_traps() -> Test {
    let mut c = Context::new(66)?.with_traps(Status::INSUFFICIENT_STORAGE);
    for x in [
        Decimal::from_parts(true, 1u8.into(), MAX_EXPONENT)?,
        "-1e800".parse()?,
    ] {
        assert!(c.airy_ai(&x).is_nan());
        assert_eq!(c.check(), Err(Status::INSUFFICIENT_STORAGE));
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        assert!(c.airy_bi(&x).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}
