//! Strictly positive zeros of integer Bessel J.
#![cfg(feature = "special")]

use numkit::{Context, Decimal as D, Rounding, Status};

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

fn check(mut cx: Context, n: i32, k: u32, lo: &D, hi: &D) {
    let mut oracle = cx;
    let expected = oracle.round(lo);
    let flags = oracle.clear_status();
    assert!(expected.total_cmp(&oracle.round(hi)).is_eq());
    assert_eq!(flags, oracle.status());
    let root = cx.bessel_j_zero(n, k);
    assert!(
        root.total_cmp(&expected).is_eq(),
        "n={n} k={k} {cx:?} got {root}, expected {expected}"
    );
    assert_eq!(cx.status(), flags);
}

#[test]
fn arb_brackets_and_signed_orders() -> Test {
    let mut count = 0;
    let mut previous = (0, 0);
    for line in include_str!("bessel_j_zeros.txt").lines() {
        let [n, k, lo, hi]: [&str; 4] = line
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "invalid reference")?;
        let (n, k) = (n.parse::<i32>()?, k.parse::<u32>()?);
        if n == previous.0 {
            assert_eq!(k, previous.1 + 1);
        } else {
            assert_eq!((n, k), (previous.0 + 1, 1));
            let mut cx = Context::new(34)?;
            assert!(cx.bessel_j_zero(previous.0, previous.1 + 1).is_nan());
            assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
        }
        previous = (n, k);
        let (lo, hi) = (lo.parse::<D>()?, hi.parse::<D>()?);
        check(Context::new(34)?, n, k, &lo, &hi);
        if matches!(
            (n, k),
            (0, 1) | (1, 3) | (5, 8) | (8, 16) | (1, 20) | (56, 1)
        ) {
            for mode in MODES {
                check(Context::new(1)?.with_rounding(mode), n, k, &lo, &hi);
                check(Context::new(34)?.with_rounding(mode), -n, k, &lo, &hi);
            }
        }
        count += 1;
    }
    assert_eq!(previous, (56, 1));
    assert_eq!(count, 506);
    Ok(())
}

#[test]
fn origin_and_work_limits() -> Test {
    let mut cx = Context::new(16)?;
    assert_eq!(cx.bessel_j(1, &D::ZERO), D::ZERO);
    assert!(cx.bessel_j_zero(1, 0).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    assert!(cx.bessel_j_zero(-1, 1) > D::from(3));
    assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
    for (n, k) in [
        (57, 1),
        (-57, 1),
        (56, 2),
        (i32::MIN, 1),
        (0, 21),
        (8, u32::MAX),
    ] {
        assert!(cx.bessel_j_zero(n, k).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    for mut c in [Context::UNLIMITED, Context::new(35)?] {
        assert!(c.bessel_j_zero(0, 1).is_nan());
        assert_eq!(c.status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn overflow_and_sticky_traps() -> Test {
    let mut cx = Context::new(3)?
        .with_exponents(-1, 0)?
        .with_traps(Status::OVERFLOW);
    cx.raise(Status::DIVISION_BY_ZERO);
    let mut down = cx.with_rounding(Rounding::Floor);
    assert_eq!(cx.bessel_j_zero(0, 4), D::INFINITY);
    assert_eq!(down.bessel_j_zero(0, 4), D::new(999, 2));
    for c in [cx, down] {
        assert!(
            c.status()
                .contains(Status::DIVISION_BY_ZERO | Status::INEXACT)
        );
        assert_eq!(c.check(), Err(Status::OVERFLOW));
    }
    Ok(())
}
