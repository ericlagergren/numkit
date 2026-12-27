//! IEEE 754-2019 recommended functions on the native words, against directed
//! MPFR vectors, exact arithmetic and the arbitrary precision methods.
#![cfg(test)]

use core::{
    fmt::{Debug, Display},
    ops::Neg,
    str::FromStr,
};

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, DecimalExpRound, DecimalInterchange, DecimalTrigRound,
    Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Rounding, Status,
};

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

/// Conditions of an ordinary rounding.
fn inexact() -> Status {
    Status::INEXACT | Status::ROUNDED
}

/// Everything that a word needs in these tests.
trait Word:
    DecimalInterchange
    + DecimalExpRound
    + DecimalTrigRound
    + FromStr<Err: Debug>
    + Neg<Output = Self>
    + Debug
    + Display
{
}
impl<T> Word for T where
    T: DecimalInterchange
        + DecimalExpRound
        + DecimalTrigRound
        + FromStr<Err: Debug>
        + Neg<Output = Self>
        + Debug
        + Display
{
}

/// Run a generic test for the ten words.
macro_rules! words {
    ($test:ident) => {
        $test::<Bid32>();
        $test::<Dpd32>();
        $test::<Bid64>();
        $test::<Dpd64>();
        $test::<Bid96>();
        $test::<Dpd96>();
        $test::<Bid128>();
        $test::<Dpd128>();
        $test::<Bid256>();
        $test::<Dpd256>();
    };
}

/// Read an operand that the format holds exactly.
fn word<T: Word>(s: &str) -> T {
    let (z, flags) = T::parse_round(s, Rounding::Down).unwrap();
    assert!(!flags.contains(Status::INEXACT), "{s}");
    z
}

/// Shared signature of the functions of one operand.
type Unary<T> = fn(T, Rounding) -> (T, Status);

/// The operations by their MPFR names.
fn unary<T: Word>(op: &str) -> Option<Unary<T>> {
    Some(match op {
        "exp10" => T::exp10_round,
        "exp2m1" => T::exp2m1_round,
        "exp10m1" => T::exp10m1_round,
        "log2p1" => T::log2p1_round,
        "log10p1" => T::log10p1_round,
        "tanpi" => T::tan_pi_round,
        "asinpi" => T::asin_pi_round,
        "acospi" => T::acos_pi_round,
        "atanpi" => T::atan_pi_round,
        _ => return None,
    })
}

const UNARY: [&str; 5] = ["exp10", "exp2m1", "exp10m1", "log2p1", "log10p1"];

fn apply<T: Word>(op: &str, x: T, mode: Rounding) -> (T, Status) {
    unary::<T>(op).unwrap()(x, mode)
}

/// Require the same representation and conditions.
fn same<T: Word>(got: (T, Status), want: (T, Status), what: &dyn Fn() -> String) {
    assert!(
        got.0.to_bits() == want.0.to_bits() && got.1 == want.1,
        "{}: {got:?}, expected {want:?}",
        what()
    );
}

/// Decode a value and its libmpdec conditions.
fn expected<T: Word>(s: &str) -> (T, Status) {
    let (value, mask) = s.split_once(':').unwrap();
    let mask = mask.parse::<u16>().unwrap();
    let mut status = Status::EMPTY;
    for (i, flag) in [
        (0, Status::CLAMPED),
        (5, Status::INEXACT),
        (7, Status::OVERFLOW),
        (8, Status::ROUNDED),
        (9, Status::SUBNORMAL),
        (10, Status::UNDERFLOW),
    ] {
        if mask & (1 << i) != 0 {
            status |= flag;
        }
    }
    (value.parse().unwrap(), status)
}

fn row<T: Word>(op: &str, args: &[&str], results: &[&str], choices: &str) {
    assert_eq!(choices.len(), MODES.len());
    let results: Vec<_> = results.iter().map(|s| expected::<T>(s)).collect();
    for (mode, i) in MODES.into_iter().zip(choices.bytes()) {
        let x = word::<T>(args[0]);
        let got = match (op, args) {
            ("atan2pi", [_, b]) => x.atan2_pi_round(word::<T>(b), mode),
            _ => apply(op, x, mode),
        };
        same(got, results[usize::from(i - b'0')], &|| {
            format!("{op}{args:?} at {} digits {mode:?}", T::DIGITS)
        });
    }
}

fn vectors(data: &str) -> usize {
    let mut count = 0;
    for line in data.lines() {
        let fields: Vec<_> = line.split_whitespace().collect();
        let [p, op, rest @ .., choices] = &fields[..] else {
            panic!("short row {line}");
        };
        let n = rest.iter().take_while(|s| !s.contains(':')).count();
        let (args, results) = rest.split_at(n);
        macro_rules! both {
            ($bid:ty, $dpd:ty) => {{
                row::<$bid>(op, args, results, choices);
                row::<$dpd>(op, args, results, choices);
            }};
        }
        match *p {
            "7" => both!(Bid32, Dpd32),
            "16" => both!(Bid64, Dpd64),
            "25" => both!(Bid96, Dpd96),
            "34" => both!(Bid128, Dpd128),
            "70" => both!(Bid256, Dpd256),
            _ => panic!("bad precision {p}"),
        }
        count += 1;
    }
    count
}

#[test]
fn mpfr() {
    // Reproduce with python3 -B tools/word_functions.py.
    let count = vectors(include_str!("word_functions.txt"));
    assert_eq!(count, include_str!("word_functions.txt").lines().count());
    assert!(count > 500);
}

#[test]
#[ignore = "requires vectors from tools/word_functions.py --full"]
fn mpfr_full() {
    let data = std::fs::read_to_string(std::env::var("WORD_VECTORS").unwrap()).unwrap();
    println!("Checked {} rows in all modes", vectors(&data));
}

/// Values that the shifted functions reach exactly, with their inverses.
fn exact_shifts<T: Word>() {
    let p = T::DIGITS;
    let nines = |n: usize| "9".repeat(n);
    for mode in MODES {
        let check = |op: &str, x: &str, want: &str| {
            let want = T::parse_round(want, mode).unwrap();
            same(apply(op, word::<T>(x), mode), want, &|| {
                format!("{op}({x}) {mode:?}")
            });
        };
        for n in 1..=p {
            let (int, frac) = (nines(n), format!("0.{}", nines(n)));
            check("log10p1", &int, &n.to_string());
            check("log10p1", &format!("-{frac}"), &format!("-{n}"));
        }
        // The exact difference can be a midpoint at P + 1 digits.
        for n in 1..=p + 6 {
            check("exp10m1", &n.to_string(), &nines(n));
            check("exp10m1", &format!("-{n}"), &format!("-0.{}", nines(n)));
        }
        for n in 0..=T::EMAX.min(2 * p as i64) {
            check("exp10", &n.to_string(), &format!("1e{n}"));
            check("exp10", &format!("-{n}"), &format!("1e-{n}"));
        }
        for x in ["3.0", "30e-1", "0.3e1"] {
            check("exp10", x, "1e3");
            check("exp10m1", x, "999");
            check("exp2m1", x, "7");
            check("log2p1", x, "2");
        }
        // Outside the normal range the ordinary conditions apply.
        for n in [
            T::EMAX - p as i64 + 1,
            T::EMAX,
            T::EMAX + 1,
            2 * T::EMAX,
            5_999_999,
        ] {
            check("exp10", &n.to_string(), &format!("1e{n}"));
            check("exp10", &format!("-{n}"), &format!("1e-{n}"));
            check(
                "exp10",
                &format!("-{}", n + p as i64 - 2),
                &format!("1e-{}", n + p as i64 - 2),
            );
        }
        // 2^n - 1 and 1 - 2^-n as strings, up to values beyond P digits.
        let (mut power, mut five) = (vec![1u8], vec![1u8]);
        let text = |m: &[u8]| -> String { m.iter().rev().map(|d| char::from(b'0' + d)).collect() };
        for n in 1..=(7 * p / 2 + 9).min(256) {
            scale(&mut power, 2);
            scale(&mut five, 5);
            let mut less = power.clone();
            less[0] -= 1;
            check("exp2m1", &n.to_string(), &text(&less));
            // 1 - 5^n / 10^n has n digits.
            let mut rest: Vec<u8> = (0..n).map(|i| 9 - five.get(i).unwrap_or(&0)).collect();
            rest[0] += 1;
            let rest = format!("0.{}", text(&rest));
            check("exp2m1", &format!("-{n}"), &format!("-{rest}"));
            if less.len() <= p {
                check("log2p1", &text(&less), &n.to_string());
            }
            if n <= p {
                check("log2p1", &format!("-{rest}"), &format!("-{n}"));
            }
        }
        // Next to an exact power the logarithm lies above the integer.
        for (op, x, n) in [
            ("log10p1", format!("1e{}", T::EMAX), T::EMAX),
            ("log10p1", format!("1e{}", p + 3), p as i64 + 3),
            ("log10p1", format!("1e{}", p - 1), p as i64 - 1),
        ] {
            let near = word::<T>(&n.to_string());
            let above = matches!(mode, Rounding::Up | Rounding::Ceiling);
            // ZeroFiveUp also moves away from a final digit of zero.
            let up = above || mode == Rounding::ZeroFiveUp;
            let (z, flags) = apply(op, word::<T>(&x), mode);
            assert_eq!(
                z,
                if up { near.next_up() } else { near },
                "{op}({x}) {mode:?}"
            );
            assert_eq!(flags, inexact());
        }
    }
}

/// Multiply decimal digits, least significant first.
fn scale(m: &mut Vec<u8>, by: u8) {
    let mut carry = 0;
    for d in m.iter_mut() {
        carry += *d * by;
        *d = carry % 10;
        carry /= 10;
    }
    if carry != 0 {
        m.push(carry);
    }
}

#[test]
fn exact_shifted_functions() {
    words!(exact_shifts);
}

/// Domain, infinities, signed zeros and NaN diagnostics.
fn special_shifts<T: Word>() {
    let (zero, one, inf) = (T::ZERO, T::ONE, T::INFINITY);
    let padded = word::<T>("-0.000");
    for mode in MODES {
        for op in UNARY {
            let f = |x| apply(op, x, mode);
            let check = |x: T, z: T, flags| {
                same(f(x), (z, flags), &|| format!("{op}({x:?}) {mode:?}"));
            };
            let quiet = word::<T>("-NaN42");
            check(quiet, quiet, Status::EMPTY);
            check(word("-sNaN42"), quiet, Status::INVALID_OPERATION);
            check(inf, inf, Status::EMPTY);
            if op == "exp10" {
                for x in [zero, -zero, padded] {
                    check(x, one, Status::EMPTY);
                }
                check(-inf, zero, Status::EMPTY);
                continue;
            }
            for x in [zero, -zero, padded] {
                check(x, x, Status::EMPTY);
            }
            if op.starts_with("exp") {
                check(-inf, -one, Status::EMPTY);
                // Beyond every exponent the result stays above -1.
                let (z, flags) = f(T::MIN);
                let toward = matches!(
                    mode,
                    Rounding::Down | Rounding::Ceiling | Rounding::ZeroFiveUp
                );
                assert_eq!(z, if toward { (-one).next_up() } else { -one });
                assert_eq!(flags, inexact());
                assert_eq!(f(T::MAX).1, inexact() | Status::OVERFLOW);
                continue;
            }
            check(-one, -inf, Status::DIVISION_BY_ZERO);
            check(word("-1.000"), -inf, Status::DIVISION_BY_ZERO);
            for x in [(-one).next_down(), T::MIN, -inf] {
                let (z, flags) = f(x);
                assert!(z.is_nan() && !z.is_signaling());
                assert_eq!(flags, Status::INVALID_OPERATION);
            }
        }
    }
}

#[test]
fn special_shifted_functions() {
    words!(special_shifts);
}

#[test]
fn constant_evaluation() {
    const POWER: (Bid64, Status) = Bid64::ONE.exp10_round(Rounding::Down);
    const NEAR: Dpd256 = Dpd256::ONE.log10p1();
    assert_eq!(POWER, ("1e1".parse().unwrap(), Status::EMPTY));
    assert_eq!(NEAR, "2".parse::<Dpd256>().unwrap().log10());
}

/// Poles, axes, diagonals and domain errors in half turns.
fn half_turns<T: Word>() {
    let (zero, one, inf) = (T::ZERO, T::ONE, T::INFINITY);
    let [quarter, half, most] = ["0.25", "0.5", "0.75"].map(word::<T>);
    let empty = Status::EMPTY;
    for mode in MODES {
        let check = |op: &str, x: T, z: T, flags| {
            // Every function here is odd except for the inverse cosine.
            let signs = if op == "acospi" { 1 } else { 2 };
            for (x, z) in [(x, z), (-x, -z)].into_iter().take(signs) {
                same(apply(op, x, mode), (z, flags), &|| {
                    format!("{op}({x:?}) {mode:?}")
                });
            }
        };
        for (x, z) in [
            ("0", zero),
            ("1", -zero),
            ("2", zero),
            ("3.0", -zero),
            ("20", zero),
            ("1e1", zero),
            ("4.00", zero),
        ] {
            check("tanpi", word(x), z, empty);
        }
        check("tanpi", T::MAX, zero, empty);
        for (x, z) in [
            ("0.5", inf),
            ("1.5", -inf),
            ("2.500", inf),
            ("1023.5", -inf),
        ] {
            check("tanpi", word(x), z, Status::DIVISION_BY_ZERO);
        }
        for (x, z) in [
            ("0.25", one),
            ("0.75", -one),
            ("1.250", one),
            ("1.75", -one),
            ("999.25", one),
        ] {
            check("tanpi", word(x), z, empty);
        }
        check("asinpi", one, half, empty);
        check("asinpi", word("1.000"), half, empty);
        check("atanpi", one, quarter, empty);
        check("atanpi", inf, half, empty);
        for (x, z) in [("0", half), ("-0.0", half), ("1.0", zero), ("-1", one)] {
            check("acospi", word(x), z, empty);
        }
        for op in ["tanpi", "asinpi", "atanpi"] {
            let padded = word::<T>("0.000");
            check(op, padded, padded, empty);
        }
        let quiet = word::<T>("-NaN42");
        for op in ["tanpi", "asinpi", "acospi", "atanpi"] {
            let f = |x| apply(op, x, mode);
            same(f(quiet), (quiet, empty), &|| op.to_string());
            let raised = (quiet, Status::INVALID_OPERATION);
            same(f(word("-sNaN42")), raised, &|| op.to_string());
            for x in [one.next_up(), T::MIN, inf, -inf] {
                if op == "atanpi" || op == "tanpi" && x.is_finite() {
                    continue;
                }
                let (z, flags) = f(x);
                assert!(z.is_nan() && !z.is_signaling(), "{op}({x:?})");
                assert_eq!(flags, Status::INVALID_OPERATION);
            }
        }

        let polar = |y: T, x: T, z: T| {
            for (y, z) in [(y, z), (-y, -z)] {
                same(y.atan2_pi_round(x, mode), (z, empty), &|| {
                    format!("atan2_pi({y:?}, {x:?}) {mode:?}")
                });
            }
        };
        let tiny = T::MIN_POSITIVE_SUBNORMAL;
        for x in [zero, tiny, one, T::MAX, inf] {
            polar(zero, x, zero);
            polar(zero, -x, one);
            polar(word("0.000"), x, zero);
        }
        for y in [tiny, one, T::MAX] {
            polar(y, inf, zero);
            polar(y, -inf, one);
            polar(y, zero, half);
            polar(y, -zero, half);
            polar(y, y, quarter);
            polar(y, -y, most);
            polar(inf, y, half);
            polar(inf, -y, half);
        }
        polar(word("2.00"), word("2"), quarter);
        polar(word("2"), word("-2.0"), most);
        polar(inf, inf, quarter);
        polar(inf, -inf, most);
        polar(inf, zero, half);
        let other = word::<T>("NaN7");
        for (y, x, z, flags) in [
            (quiet, word("sNaN7"), other, Status::INVALID_OPERATION),
            (one, quiet, quiet, empty),
            (other, quiet, other, empty),
        ] {
            let got = y.atan2_pi_round(x, mode);
            same(got, (z, flags), &|| format!("atan2_pi({y:?}, {x:?})"));
        }
    }
}

#[test]
fn half_turn_functions() {
    words!(half_turns);
}

#[test]
fn mixed_encodings() {
    let y = Bid64::ONE;
    let x = "-3".parse::<Dpd64>().unwrap();
    let want = y.atan2_pi_round(Bid64::from(x), Rounding::Floor);
    assert_eq!(y.atan2_pi_round(x, Rounding::Floor), want);
    assert_eq!(y.atan2_pi(-y).to_string(), "0.75");
}

/// The arbitrary precision methods are independent of the word kernels.
#[cfg(feature = "alloc")]
mod context {
    use numkit::{Context, Decimal};

    use super::{MODES, Rounding, UNARY, Word, apply, word};
    use crate::{Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256};

    /// A context with the precision and exponents of a word.
    pub(super) fn matching<T: Word>(mode: Rounding) -> Context {
        match T::DIGITS {
            7 => Context::DECIMAL32,
            16 => Context::DECIMAL64,
            25 => Context::DECIMAL96,
            34 => Context::DECIMAL128,
            _ => Context::DECIMAL256,
        }
        .with_rounding(mode)
    }

    /// Compare the representation, including the quantum, and conditions.
    pub(super) fn agree<T: Word>(
        got: (T, numkit::Status),
        want: &Decimal,
        cx: &Context,
        what: &dyn Fn() -> String,
    ) {
        assert_eq!(
            (got.0.to_string(), got.1),
            (want.to_string(), cx.status()),
            "{}",
            what()
        );
    }

    fn shifts<T: Word>()
    where
        Decimal: From<T>,
    {
        let inputs = [
            "0", "-0", "0.0", "1", "2", "-3", "2.50", "9", "99.0", "-0.99", "0.5", "-0.5", "1e1",
            "20", "-20", "1e-9", "-1e-9", "123.4567", "-1", "-2", "inf", "-inf", "NaN7", "sNaN7",
            "1e-50", "-1e-50", "300", "-300", "7000", "-7000", "1e60", "-1e60",
        ];
        for mode in MODES {
            for op in UNARY {
                for s in inputs {
                    let mut cx = matching::<T>(mode);
                    let x = word::<T>(s);
                    let f = match op {
                        "exp10" => |c: &mut Context, x: &Decimal| c.exp10(x),
                        "exp2m1" => |c: &mut Context, x: &Decimal| c.exp2m1(x),
                        "exp10m1" => |c: &mut Context, x: &Decimal| c.exp10m1(x),
                        "log2p1" => |c: &mut Context, x: &Decimal| c.log2p1(x),
                        _ => |c: &mut Context, x: &Decimal| c.log10p1(x),
                    };
                    let want = f(&mut cx, &Decimal::from(x));
                    agree(apply(op, x, mode), &want, &cx, &|| {
                        format!("{op}({s}) at {} digits {mode:?}", T::DIGITS)
                    });
                }
            }
        }
    }

    fn turns<T: Word>()
    where
        Decimal: From<T>,
    {
        let inputs = [
            "0", "-0", "1", "-1", "0.5", "-0.5", "0.25", "-0.25", "0.75", "1.5", "2.5", "3", "-20",
            "0.3", "-0.9999", "0.99999", "1.001", "1e-9", "-1e-50", "1e60", "123.4567", "inf",
            "-inf", "NaN7", "sNaN7",
        ];
        for mode in MODES {
            for s in inputs {
                let x = word::<T>(s);
                let d = Decimal::from(x);
                for op in ["tanpi", "asinpi", "acospi", "atanpi"] {
                    let mut cx = matching::<T>(mode);
                    let want = match op {
                        "tanpi" => cx.tan_pi(&d),
                        "asinpi" => cx.asin_pi(&d),
                        "acospi" => cx.acos_pi(&d),
                        _ => cx.atan_pi(&d),
                    };
                    agree(apply(op, x, mode), &want, &cx, &|| {
                        format!("{op}({s}) at {} digits {mode:?}", T::DIGITS)
                    });
                }
                for t in inputs {
                    let mut cx = matching::<T>(mode);
                    let y = word::<T>(t);
                    let want = cx.atan2_pi(&d, &Decimal::from(y));
                    agree(x.atan2_pi_round(y, mode), &want, &cx, &|| {
                        format!("atan2_pi({s}, {t}) at {} digits {mode:?}", T::DIGITS)
                    });
                }
            }
        }
    }

    #[test]
    fn half_turn_functions() {
        words!(turns);
    }

    #[test]
    fn shifted_functions() {
        words!(shifts);
    }
}
