//! Native directed arbitrary-base logarithms and independent MPFR vectors.
#![cfg(test)]

use core::{fmt::Debug, str::FromStr};

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, DecimalExpRound, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
    InterchangeContext, Rounding, Status,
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

fn compare<T: DecimalExpRound + FromStr + Debug>(
    arg: &str,
    base: &str,
    lo: &str,
    hi: &str,
    choices: &str,
) where
    T::Err: Debug,
{
    let x = arg.parse::<T>().unwrap();
    let b = base.parse::<T>().unwrap();
    let lo = lo.parse::<T>().unwrap();
    let hi = hi.parse::<T>().unwrap();
    assert_eq!(choices.len(), MODES.len());
    for (mode, choice) in MODES.into_iter().zip(choices.bytes()) {
        let want = match choice {
            b'L' => lo,
            b'U' => hi,
            _ => panic!("bad bound"),
        };
        let (got, flags) = x.log_base_round(b, mode);
        assert_eq!(got.exponent(), want.exponent());
        assert_eq!(
            (got, flags),
            (want, Status::INEXACT | Status::ROUNDED),
            "log_{base}({arg}) {mode:?}"
        );
    }
}

#[test]
fn directed_mpfr() {
    // Reproduce with python3 -B tools/log_base.py. Each row gives the two
    // neighbors and selects one for every mode in MODES.
    let mut count = 0;
    for line in include_str!("log_base.txt").lines() {
        let mut row = line.split_whitespace();
        let [prec, x, b, lo, hi, choices] = [(); 6].map(|_| row.next().unwrap());
        assert!(row.next().is_none());
        macro_rules! both {
            ($bid:ty,$dpd:ty) => {{
                compare::<$bid>(x, b, lo, hi, choices);
                compare::<$dpd>(x, b, lo, hi, choices);
            }};
        }
        match prec {
            "7" => both!(Bid32, Dpd32),
            "16" => both!(Bid64, Dpd64),
            "25" => both!(Bid96, Dpd96),
            "34" => both!(Bid128, Dpd128),
            "70" => both!(Bid256, Dpd256),
            _ => panic!("bad precision"),
        }
        count += 2 * MODES.len();
    }
    assert_eq!(count, 2000);
}

#[test]
fn exact_and_special() {
    macro_rules! check {
        ($ty:ty,$other:ty) => {{
            let one = <$ty>::ONE;
            let zero = <$ty>::ZERO;
            let inf = <$ty>::INFINITY;
            let two = "2".parse::<$other>().unwrap();
            let half = "0.5".parse::<$other>().unwrap();
            for mode in MODES {
                for (x, b, want) in [
                    ("27", "9", "1.5"),
                    ("9", "81", "0.5"),
                    ("243", "81", "1.25"),
                    ("0.027", "0.09", "1.5"),
                    ("8", "0.25", "-1.5"),
                    ("0.2", "25", "-0.5"),
                    ("0.01", "1e8", "-0.25"),
                    ("1.23000", "1.23", "1"),
                    ("1", "0.5", "0"),
                ] {
                    let x = x.parse::<$ty>().unwrap();
                    let b = b.parse::<$other>().unwrap();
                    let (z, f) = x.log_base_round(b, mode);
                    assert_eq!(z.to_bits(), want.parse::<$ty>().unwrap().to_bits());
                    assert_eq!(f, Status::EMPTY);
                }
                for x in [zero, -zero] {
                    assert_eq!(
                        x.log_base_round(two, mode),
                        (-inf, Status::DIVISION_BY_ZERO)
                    );
                    assert_eq!(
                        x.log_base_round(half, mode),
                        (inf, Status::DIVISION_BY_ZERO)
                    );
                }
                assert_eq!(inf.log_base_round(two, mode), (inf, Status::EMPTY));
                assert_eq!(inf.log_base_round(half, mode), (-inf, Status::EMPTY));
                for b in [zero, -zero, one, -one, inf, -inf] {
                    let (z, f) = one.log_base_round(b, mode);
                    assert!(z.is_nan());
                    assert_eq!(f, Status::INVALID_OPERATION);
                }
                for x in [-one, -inf] {
                    assert_eq!(x.log_base_round(two, mode).1, Status::INVALID_OPERATION);
                }
                let nan = "NaN11".parse::<$ty>().unwrap();
                let snan = "-sNaN42".parse::<$other>().unwrap();
                let (z, f) = nan.log_base_round(snan, mode);
                assert_eq!(z.to_bits(), "-NaN42".parse::<$ty>().unwrap().to_bits());
                assert_eq!(f, Status::INVALID_OPERATION);
                assert_eq!(nan.log_base_round(zero, mode).0.to_bits(), nan.to_bits());
                assert_eq!(nan.log_base_round(zero, mode).1, Status::EMPTY);
            }
        }};
    }
    check!(Bid32, Dpd32);
    check!(Dpd32, Bid32);
    check!(Bid64, Dpd64);
    check!(Dpd64, Bid64);
    check!(Bid96, Dpd96);
    check!(Dpd96, Bid96);
    check!(Bid128, Dpd128);
    check!(Dpd128, Bid128);
    check!(Bid256, Dpd256);
    check!(Dpd256, Bid256);
}

#[test]
fn repeated_traps() {
    let mut cx = InterchangeContext::new(Rounding::Floor);
    cx.traps = Status::INEXACT;
    let two = "2".parse::<Bid64>().unwrap();
    let three = "3".parse::<Dpd64>().unwrap();
    for _ in 0..2 {
        let (result, flags) = cx.scope(|c| c.checked(|nested| nested.log_base(two, three)));
        assert_eq!(result, Err(Status::INEXACT));
        assert_eq!(flags, Status::INEXACT | Status::ROUNDED);
    }
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(cx.log_base(two, two), Bid64::ONE);
    assert_eq!(cx.status(), Status::EMPTY);
}

#[test]
fn unresolved_boundary() {
    // x² = b + 10^-138. The quotient is just above 1/2. The enclosure
    // proves the nearest result but cannot resolve a directed boundary.
    let x = format!("2.{}1", "0".repeat(68)).parse::<Bid256>().unwrap();
    let base = format!("4.{}4", "0".repeat(68)).parse::<Dpd256>().unwrap();
    let half = "0.5".parse::<Bid256>().unwrap();
    assert_eq!(
        x.log_base_round(base, Rounding::HalfEven),
        (half, Status::INEXACT | Status::ROUNDED)
    );
    let mut cx = InterchangeContext::new(Rounding::Ceiling);
    cx.traps = Status::INSUFFICIENT_STORAGE;
    let z = cx.log_base(x, base);
    assert!(z.is_nan());
    assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    assert_eq!(cx.check(), Err(Status::INSUFFICIENT_STORAGE));
}
