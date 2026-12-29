//! Real Hurwitz zeta with independent Arb enclosures.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

const MODES: [Rounding; 10] = [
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
];

#[test]
fn independent_arb_bounds() -> Test {
    let mut count = 0;
    for line in include_str!("hurwitz_zeta.txt").lines() {
        let [s, a, lo, hi]: [Decimal; 4] = line
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "invalid fixture")?;
        let modes = if s.is_integer() {
            &MODES[..]
        } else {
            &[Rounding::HalfEven, Rounding::Floor, Rounding::Ceiling]
        };
        for &mode in modes {
            let p = if s == Decimal::new(15, 1) || s == Decimal::from(64) {
                96
            } else {
                34
            };
            let mut c = Context::new(p)?.with_rounding(mode);
            let mut oracle = c;
            let expected = oracle.round(&lo);
            assert!(expected.total_cmp(&oracle.round(&hi)).is_eq());
            let got = c.hurwitz_zeta(&s, &a);
            assert!(
                got.total_cmp(&expected).is_eq(),
                "ζ({s},{a}) {mode:?} got {got} expected {expected} {:?}",
                c.status()
            );
            assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
            count += 1;
        }
    }
    assert_eq!(count, 106);
    Ok(())
}

#[test]
fn special_values_and_limits() -> Test {
    let one = Decimal::ONE;
    let mut c = Context::UNLIMITED;
    let half = Decimal::new(5, 1);
    for zero in [Decimal::ZERO, -Decimal::ZERO] {
        assert_eq!(c.hurwitz_zeta(&zero, &half), Decimal::ZERO);
        assert_eq!(c.hurwitz_zeta(&zero, &one), -&half);
    }
    assert_eq!(
        c.hurwitz_zeta(&one, &"-NaN3".parse::<Decimal>()?)
            .to_string(),
        "-NaN3"
    );
    assert_eq!(c.clear_status(), Status::EMPTY);
    assert_eq!(c.hurwitz_zeta(&one, &half), Decimal::INFINITY);
    assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
    for (s, a) in [
        (-&one, one.clone()),
        (one.clone(), Decimal::ZERO),
        (half.clone(), -&half),
        (half.clone(), Decimal::INFINITY),
        (Decimal::INFINITY, one.clone()),
        ("sNaN3".parse()?, one.clone()),
    ] {
        assert!(c.hurwitz_zeta(&s, &a).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    for mut c in [Context::UNLIMITED, Context::new(97)?] {
        let y = c.hurwitz_zeta(&half, &one);
        if numkit::FloatContext::is_unlimited(&c) {
            assert!(y.is_nan());
            assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        } else {
            assert!(y.is_finite() && y.precision() == 97);
            assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    let mut c = Context::new(20)?;
    // Rounded from independent 50-place Arb enclosures, except for
    // the two limiting values, which follow from strict tail bounds.
    for (s, a, expected) in [
        ("64.01", "1", "1.0000000000000000001"),
        ("150", "2", "7.0064923216240853546e-46"),
        ("1e-1001", "1", "-0.5"),
        ("1e1001", "1", "1"),
        ("0.5", "1e1001", "-6.3245553203367586640e500"),
        ("0.5", "1e-1001", "3.1622776601683793320e500"),
    ] {
        assert_eq!(
            c.hurwitz_zeta(&s.parse::<Decimal>()?, &a.parse::<Decimal>()?),
            expected.parse::<Decimal>()?,
            "{s}, {a}"
        );
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    c.rounding = Rounding::Ceiling;
    assert_eq!(
        c.hurwitz_zeta(&"1e1001".parse::<Decimal>()?, &one),
        c.next_plus(&one)
    );
    Ok(())
}

#[test]
fn extreme_shifts_and_rounding() -> Test {
    let mut c = Context::new(21)?;
    let s = Decimal::from(2);
    for (shift, leading) in [
        ("1e-1000", "1e2000"),
        ("1e1000", "1e-1000"),
        ("1e-1001", "1e2002"),
        ("1e1001", "1e-1001"),
    ] {
        let a: Decimal = shift.parse()?;
        let y: Decimal = leading.parse()?;
        c.rounding = Rounding::Floor;
        assert_eq!(c.hurwitz_zeta(&s, &a), y);
        c.rounding = Rounding::Ceiling;
        assert_eq!(c.hurwitz_zeta(&s, &a), c.next_plus(&y));
        assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    }
    let mut narrow = c.with_exponents(-4, 4)?.with_traps(Status::INEXACT);
    narrow.raise(Status::DIVISION_BY_ZERO);
    assert_eq!(
        narrow.hurwitz_zeta(&s, &"1e-1000".parse::<Decimal>()?),
        Decimal::INFINITY
    );
    assert_eq!(narrow.check(), Err(Status::INEXACT));
    assert!(
        narrow
            .clear_status()
            .contains(Status::DIVISION_BY_ZERO | Status::OVERFLOW)
    );
    assert_eq!(
        narrow.hurwitz_zeta(&s, &"1e1000".parse::<Decimal>()?),
        narrow.next_plus(&Decimal::ZERO)
    );
    assert!(
        narrow
            .status()
            .contains(Status::SUBNORMAL | Status::UNDERFLOW)
    );
    Ok(())
}

#[test]
fn pi_identity_and_shift_recurrence() -> Test {
    let half = Decimal::new(5, 1);
    let mut c = Context::new(96)?;
    let mut work = Context::new(180)?;
    let pi = work.frac_pi_2();
    let square = work.mul(&pi, &pi);
    assert_eq!(
        c.hurwitz_zeta(&Decimal::from(2), &half),
        c.mul(&square, &Decimal::from(2))
    );
    // ζ(1/2,1/4) − ζ(1/2,5/4) = 2.
    let s = half;
    let mut work = Context::new(52)?;
    let a = work.hurwitz_zeta(&s, &Decimal::new(25, 2));
    let b = work.hurwitz_zeta(&s, &Decimal::new(125, 2));
    assert_eq!(Context::new(45)?.sub(&a, &b), Decimal::from(2));
    Ok(())
}

#[test]
fn refines_past_256_places_for_a_near_power_of_ten() -> Test {
    // The first summand is just below 10^800. Its tiny displacement
    // cannot be resolved at 256 places, even though nearest is clear.
    let shift: Decimal = format!("1.{}1e-400", "0".repeat(299)).parse()?;
    for mode in [Rounding::HalfEven, Rounding::Floor] {
        let mut c = Context::new(34)?.with_rounding(mode);
        let top = Decimal::new(1, -800);
        let want = if mode == Rounding::Floor {
            c.next_minus(&top)
        } else {
            top
        };
        assert_eq!(c.hurwitz_zeta(&Decimal::from(2), &shift), want);
        assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}
