//! Independent MPFR bounds, resource exhaustion and exceptional conditions.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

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

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn directed_mpfr() -> Test {
    let mut count = 0;
    for line in include_str!("decimal_roots.txt").lines() {
        let mut fields = line.split_whitespace();
        let p = fields.next().unwrap().parse()?;
        let emin = fields.next().unwrap().parse()?;
        let emax = fields.next().unwrap().parse()?;
        let n: i32 = fields.next().unwrap().parse()?;
        let x: Decimal = fields.next().unwrap().parse()?;
        let mut cx = Context::new(p)?
            .with_exponents(emin, emax)?
            .with_clamp(true);
        for mode in MODES {
            cx.rounding = mode;
            let (number, bits) = fields.next().unwrap().split_once(':').unwrap();
            let mask = bits.parse::<u16>()?;
            let mut expected = Status::EMPTY;
            for (bit, flag) in [
                (0, Status::CLAMPED),
                (5, Status::INEXACT),
                (7, Status::OVERFLOW),
                (8, Status::ROUNDED),
                (9, Status::SUBNORMAL),
                (10, Status::UNDERFLOW),
            ] {
                if mask & (1 << bit) != 0 {
                    expected |= flag;
                }
            }
            let got = if n < 0 {
                cx.recip_nth_root(&x, n.unsigned_abs())
            } else {
                cx.nth_root(&x, n.unsigned_abs())
            };
            let flags = cx.clear_status();
            assert_eq!(got.to_string(), number, "{x} degree={n} {mode:?} {flags:?}");
            assert_eq!(flags, expected, "{x} degree={n} {mode:?}");
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 520);
    Ok(())
}

#[test]
fn perfect_powers_and_preferred_exponent() -> Test {
    let mut cx = Context::UNLIMITED;
    assert_eq!(cx.nth_root(&Decimal::from(8192), 13), Decimal::from(2));
    assert_eq!(
        cx.nth_root(&Decimal::new(-80000, 4), 3).to_string(),
        "-2.00"
    );
    assert_eq!(
        cx.recip_nth_root(&Decimal::new(-80000, 4), 3),
        Decimal::new(-5, 1)
    );
    let huge: Decimal = "1e999999999999999999".parse()?;
    assert_eq!(cx.nth_root(&huge, 3).exponent(), 333_333_333_333_333_333);
    assert_eq!(
        cx.recip_nth_root(&huge, 3).exponent(),
        -333_333_333_333_333_333
    );
    assert_eq!(cx.clear_status(), Status::EMPTY);
    assert!(cx.nth_root(&Decimal::from(2), 4).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    assert!(cx.recip_nth_root(&Decimal::from(81), 4).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);

    let mut narrow = Context::new(3)?.with_exponents(-2, 2)?;
    // The exact root overflows here but its reciprocal fits exactly.
    assert_eq!(
        narrow.recip_nth_root(&Decimal::new(1, -6), 2),
        Decimal::new(1, 3)
    );
    assert_eq!(narrow.clear_status(), Status::SUBNORMAL);
    assert_eq!(
        narrow.recip_nth_root(&Decimal::new(2, -6), 2),
        Decimal::new(7, 4)
    );
    assert_eq!(
        narrow.clear_status(),
        Status::SUBNORMAL | Status::UNDERFLOW | Status::ROUNDED | Status::INEXACT
    );
    Ok(())
}

#[test]
fn signs_domains_and_diagnostics() -> Test {
    let mut cx = Context::new(5)?;
    for negative in [false, true] {
        let z: Decimal = if negative { "-0.0000" } else { "0.0000" }.parse()?;
        let root = cx.nth_root(&z, 3);
        assert!(root.is_zero());
        assert_eq!(root.is_sign_negative(), negative);
        assert_eq!(root.exponent(), -2);
        assert_eq!(cx.status(), Status::EMPTY);
        let inf = cx.recip_nth_root(&z, 2);
        assert!(inf.is_infinite());
        assert_eq!(inf.is_sign_negative(), negative);
        assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
        assert_eq!(cx.nth_root(&inf, 5), inf);
        let inv = cx.recip_nth_root(&inf, 5);
        assert!(inv.is_zero());
        assert_eq!(inv.is_sign_negative(), negative);
        assert_eq!(inv.exponent(), cx.etiny());
        assert_eq!(cx.clear_status(), Status::CLAMPED);
    }
    for x in [-Decimal::ONE, -Decimal::INFINITY] {
        assert!(cx.nth_root(&x, 2).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        assert!(cx.recip_nth_root(&x, 4).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    assert!(cx.nth_root(&Decimal::ZERO, 0).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    assert!(cx.recip_nth_root(&Decimal::ONE, 0).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    let nan: Decimal = "-NaN234".parse()?;
    assert_eq!(cx.nth_root(&nan, 0).to_string(), "-NaN234");
    assert_eq!(cx.status(), Status::EMPTY);
    let snan: Decimal = "sNaN123".parse()?;
    assert_eq!(cx.recip_nth_root(&snan, 4).to_string(), "NaN123");
    assert_eq!(cx.status(), Status::INVALID_OPERATION);
    Ok(())
}

#[test]
fn large_degrees_and_traps() -> Test {
    let mut cx = Context::new(20)?;
    cx.traps = Status::INEXACT;
    cx.raise(Status::OVERFLOW);
    let two = Decimal::from(2);
    for (n, root, recip) in [
        (u32::MAX, "1.0000000001613859042", "0.99999999983861409578"),
        (1025, "1.0006764698543632684", "0.99932398744774950023"),
        (1024, "1.0006771306930663567", "0.99932332750265075236"),
    ] {
        assert_eq!(cx.nth_root(&two, n).to_string(), root);
        assert_eq!(cx.recip_nth_root(&two, n).to_string(), recip);
    }
    for n in [1024, u32::MAX] {
        assert_eq!(cx.nth_root(&Decimal::ONE, n), Decimal::ONE);
    }
    assert_eq!(
        cx.clear_status(),
        Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
    );
    for _ in 0..2 {
        assert_eq!(
            cx.checked(|c| c.recip_nth_root(&two, 3)),
            Err(Status::INEXACT)
        );
    }
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    let mut large = Context::new(100_001)?;
    assert_eq!(large.nth_root(&two, 2), large.sqrt(&two));
    Ok(())
}

#[test]
fn perfect_cubes_before_padding() -> Result<(), Box<dyn std::error::Error>> {
    for mode in MODES {
        for text in [
            "8",
            "-8.000",
            "0.000027",
            "80e-1",
            "8e-301",
            "8000000000000000000000000000000000000000000000",
        ] {
            let x = text.parse::<Decimal>()?;
            let mut a = Context::new(100)?.with_rounding(mode);
            let mut b = a;
            assert!(a.cbrt(&x).total_cmp(&b.nth_root(&x, 3)).is_eq());
            assert_eq!(a.status(), b.status());
        }
    }
    Ok(())
}

#[test]
fn cube_root_distinguishes_long_neighbors_of_a_tie() -> Test {
    // 15.625 = 2.5^3. Vary a digit well beyond the rounding precision.
    let below: Decimal = "15.62499999999999999999999999999999999999".parse()?;
    let tie = Decimal::new(15625, 3);
    let above: Decimal = "15.62500000000000000000000000000000000001".parse()?;
    let mut cx = Context::new(1)?;
    for (mode, ties) in [
        (Rounding::HalfEven, [2, -2]),
        (Rounding::HalfUp, [3, -3]),
        (Rounding::HalfCeiling, [3, -2]),
        (Rounding::HalfFloor, [2, -3]),
    ] {
        cx.rounding = mode;
        for (x, expected) in [(&below, 2), (&tie, ties[0]), (&above, 3)] {
            assert_eq!(cx.cbrt(x), Decimal::from(expected));
            assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
        for (x, expected) in [(-&below, -2), (-&tie, ties[1]), (-&above, -3)] {
            assert_eq!(cx.cbrt(&x), Decimal::from(expected));
            assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    Ok(())
}
