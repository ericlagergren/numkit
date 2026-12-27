//! Check the bytes and GDA conditions of valid exponents beyond i64.
//! Regenerate the positive words with `node tools/exponent_words.mjs`.
#![cfg(test)]

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, DecimalInterchange, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
    Rounding, Status,
};

/// Whether a nonzero magnitude rounds up to infinity or the least subnormal.
/// Neither case is a tie. The retained digits for 05UP are 9 and 0.
fn directions(mode: Rounding, negative: bool) -> (bool, bool) {
    match mode {
        Rounding::Down => (false, false),
        Rounding::Up => (true, true),
        Rounding::Ceiling => (!negative, !negative),
        Rounding::Floor => (negative, negative),
        Rounding::ZeroFiveUp => (false, true),
        _ => (true, false),
    }
}

#[track_caller]
fn check<T: DecimalInterchange>(
    pair: (T, Status),
    expected: (&str, Status),
    text: &str,
    mode: Rounding,
) {
    let mut word: Vec<u8> = expected
        .0
        .as_bytes()
        .as_chunks::<2>()
        .0
        .iter()
        .map(|b| u8::from_str_radix(std::str::from_utf8(b).unwrap(), 16).unwrap())
        .collect();
    if text.starts_with('-') {
        word[0] |= 0x80;
    }
    let bytes = pair.0.to_be_bytes();
    assert_eq!(bytes.as_ref(), word.as_slice(), "{text} {mode:?}");
    assert_eq!(pair.1, expected.1, "{text} {mode:?}");
}

#[test]
fn extreme_exponents() {
    let mut rows = include_str!("exponent_words.txt").lines();
    let rounded = Status::INEXACT | Status::ROUNDED;
    let overflow = rounded | Status::OVERFLOW;
    let tiny = rounded | Status::SUBNORMAL | Status::UNDERFLOW;
    let long = "9".repeat(400);
    macro_rules! run {
        ($t:ident) => {{
            let row: Vec<_> = rows.next().unwrap().split_ascii_whitespace().collect();
            let [name, max, inf, top, least, zero]: [&str; 6] = row.try_into().unwrap();
            assert_eq!(name, stringify!($t));
            for mode in [
                Rounding::HalfEven,
                Rounding::HalfUp,
                Rounding::HalfDown,
                Rounding::HalfCeiling,
                Rounding::HalfFloor,
                Rounding::Up,
                Rounding::Down,
                Rounding::Ceiling,
                Rounding::Floor,
                Rounding::ZeroFiveUp,
            ] {
                for sign in ["", "-"] {
                    let (infinite, increment) = directions(mode, sign == "-");
                    let expected = [
                        (if infinite { inf } else { max }, overflow),
                        (top, Status::CLAMPED),
                        if increment {
                            (least, tiny)
                        } else {
                            (zero, tiny | Status::CLAMPED)
                        },
                        (zero, Status::CLAMPED),
                    ];
                    for e in ["9223372036854775809", long.as_str()] {
                        let fields = [
                            format!("{sign}1E+{e}"),
                            format!("{sign}0E+{e}"),
                            format!("{sign}1E-{e}"),
                            format!("{sign}0E-{e}"),
                        ];
                        let input = fields.each_ref().map(String::as_str);
                        let mut out = [($t::ONE, Status::EMPTY); 4];
                        $t::batch_parse_round(&input, &mut out, mode).unwrap();
                        for ((s, pair), want) in input.into_iter().zip(out).zip(expected) {
                            check(pair, want, s, mode);
                            check($t::parse_round(s, mode).unwrap(), want, s, mode);
                            check($t::const_parse_round(s, mode).unwrap(), want, s, mode);
                        }
                    }
                }
            }
        }};
    }
    run!(Bid32);
    run!(Dpd32);
    run!(Bid64);
    run!(Dpd64);
    run!(Bid96);
    run!(Dpd96);
    run!(Bid128);
    run!(Dpd128);
    run!(Bid256);
    run!(Dpd256);
    assert_eq!(rows.next(), None);
}
