//! Native power conditions, mixed encodings and directed MPFR reference cases.
#![cfg(test)]

use core::{fmt::Debug, str::FromStr};

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, DecimalInterchange, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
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

#[test]
fn mixed_encodings_and_traps() {
    const CUBE: (Dpd64, Status) = Dpd64::ONE.pow_round(Dpd64::ONE, Rounding::Floor);
    assert_eq!(CUBE, (Dpd64::ONE, Status::EMPTY));
    let mut cx = InterchangeContext::new(Rounding::Floor);
    cx.traps = Status::INEXACT;
    let half: Dpd64 = "0.5".parse().unwrap();
    let z = cx.checked(|outer| {
        let (x, f) = outer.scope(|inner| inner.pow(Bid64::parse_exact("4").unwrap(), half));
        assert_eq!(f, Status::ROUNDED | Status::INEXACT);
        assert_eq!(x.to_string(), "2.000000000000000");
        x
    });
    assert_eq!(z, Err(Status::INEXACT));
    assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
    let three = Bid64::parse_exact("3").unwrap();
    assert_eq!(cx.pow(-Dpd64::ZERO, -three), Dpd64::NEG_INFINITY);
    assert_eq!(
        cx.pow(-Dpd64::ZERO, three).to_bits(),
        (-Dpd64::ZERO).to_bits()
    );
    assert_eq!(cx.status(), Status::EMPTY);
    assert!(cx.pow(Bid64::ZERO, Dpd64::ZERO).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    assert!(cx.pow(-Bid64::ONE, half).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    let s: Dpd64 = "-sNaN42".parse().unwrap();
    let q: Bid64 = "-NaN42".parse().unwrap();
    assert_eq!(cx.pow(Bid64::NAN, s).to_bits(), q.to_bits());
    assert_eq!(cx.status(), Status::INVALID_OPERATION);
}

#[test]
fn narrow_boundaries() {
    let x: Bid256 = format!("1.{}32", "0".repeat(67)).parse().unwrap();
    let y: Dpd256 = format!("-0.25{}5", "0".repeat(66)).parse().unwrap();
    let low: Bid256 = format!("0.{}2", "9".repeat(68)).parse().unwrap();
    let flags = Status::INEXACT | Status::ROUNDED;
    // The cubic terms cancel. The first positive correction is O(10^-272).
    assert_eq!(
        DecimalInterchange::pow_round(x, y, Rounding::Floor),
        (low, flags)
    );
    assert_eq!(
        DecimalInterchange::pow_round(x, y, Rounding::Ceiling),
        (low.next_up(), flags)
    );
    let a: Bid64 = "1.000000000000001".parse().unwrap();
    let huge: Bid64 = "1e300".parse().unwrap();
    assert_eq!(
        a.pow_round(huge, Rounding::Down),
        (Bid64::MAX, flags | Status::OVERFLOW)
    );
    assert_eq!(
        a.pow_round(-huge, Rounding::Ceiling),
        (
            Bid64::MIN_POSITIVE_SUBNORMAL,
            flags | Status::SUBNORMAL | Status::UNDERFLOW
        )
    );
}

fn compare<T>(x: &str, y: &str, r: Rounding, expected: &str)
where
    T: DecimalInterchange + FromStr + Debug,
    T::Err: Debug,
{
    let (base, exponent) = (x.parse::<T>().unwrap(), y.parse::<T>().unwrap());
    let (z, flags) = base.pow_round(exponent, r);
    // All generated cases have positive bases and inexact results, so
    // both contracts agree on the sign, quantum and every status flag.
    let (real, conditions) = base.powr_round(exponent, r);
    assert_eq!(real.total_cmp(&z), core::cmp::Ordering::Equal);
    assert_eq!(conditions, flags);
    let (value, mask) = expected.split_once(':').unwrap();
    let want = value.parse::<T>().unwrap();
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
    assert_eq!(z.exponent(), want.exponent());
    assert_eq!(
        (z, z.is_sign_negative(), flags),
        (want, want.is_sign_negative(), status),
        "{x}^{y} p={} {r:?}, expected {expected}",
        T::DIGITS
    );
}

#[test]
#[ignore = "requires vectors from tools/native_power.py"]
fn mpfr() {
    let data = std::fs::read_to_string(std::env::var("POWER_VECTORS").unwrap()).unwrap();
    let mut checked = 0;
    for row in data.lines() {
        let mut parts = row.split_whitespace();
        let p = parts.next().unwrap();
        let x = parts.next().unwrap();
        let y = parts.next().unwrap();
        for mode in MODES {
            let want = parts.next().unwrap();
            match p {
                "7" => {
                    compare::<Bid32>(x, y, mode, want);
                    compare::<Dpd32>(x, y, mode, want);
                }
                "16" => {
                    compare::<Bid64>(x, y, mode, want);
                    compare::<Dpd64>(x, y, mode, want);
                }
                "25" => {
                    compare::<Bid96>(x, y, mode, want);
                    compare::<Dpd96>(x, y, mode, want);
                }
                "34" => {
                    compare::<Bid128>(x, y, mode, want);
                    compare::<Dpd128>(x, y, mode, want);
                }
                "70" => {
                    compare::<Bid256>(x, y, mode, want);
                    compare::<Dpd256>(x, y, mode, want);
                }

                _ => panic!("unknown precision {p}"),
            }
            checked += 2;
        }
        assert!(parts.next().is_none());
    }
    assert_eq!(checked, 7240);
}
