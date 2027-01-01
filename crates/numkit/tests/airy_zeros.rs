//! Negative roots counted from the origin, including directed rounding.
#![cfg(feature = "special")]

use numkit::{Context, Decimal as D, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;
type Root = fn(&mut Context, u32) -> D;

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

fn check(mut cx: Context, root: Root, k: u32, lo: &D, hi: &D) -> D {
    let mut oracle = cx;
    let expected = oracle.round(lo);
    let flags = oracle.clear_status();
    assert!(expected.total_cmp(&oracle.round(hi)).is_eq());
    assert_eq!(flags, oracle.status());
    let value = root(&mut cx, k);
    assert!(
        value.total_cmp(&expected).is_eq(),
        "k={k} {cx:?} got {value}, expected {expected}"
    );
    assert_eq!(cx.status(), flags);
    value
}

#[test]
fn arb_bounds_and_rounding_boundaries() -> Test {
    let mut count = 0;
    let mut previous = D::ZERO;
    for line in include_str!("airy_zeros.txt").lines() {
        let [name, k, lo, hi]: [&str; 4] = line
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "invalid reference")?;
        let k = k.parse::<u32>()?;
        let (root, index): (Root, _) = if count < 38 {
            assert_eq!(name, "Ai");
            (Context::airy_ai_zero, count + 1)
        } else {
            assert_eq!(name, "Bi");
            (Context::airy_bi_zero, count - 38 + 1)
        };
        assert_eq!(k, index);
        let (lo, hi) = (lo.parse::<D>()?, hi.parse::<D>()?);
        let value = check(Context::new(34)?, root, k, &lo, &hi);
        assert!(value < D::ZERO && (k == 1 || value < previous));
        previous = value;
        // Ai(24th) is within 0.00012 ulp of a midpoint at p=7.
        // Bi(26th) is within 0.00009 ulp of a grid point at p=14.
        let precision = match (name, k) {
            (_, 1) => Some(1),
            ("Ai", 24) => Some(7),
            ("Bi", 26) => Some(14),
            (_, 32) | ("Ai", 38) | ("Bi", 39) => Some(34),
            _ => None,
        };
        if let Some(p) = precision {
            for mode in MODES {
                let y = check(Context::new(p)?.with_rounding(mode), root, k, &lo, &hi);
                assert!(y.is_sign_negative());
            }
        }
        count += 1;
    }
    assert_eq!(count, 77);
    Ok(())
}

#[test]
fn overflow_direction_and_traps() -> Test {
    for root in [Context::airy_ai_zero, Context::airy_bi_zero] {
        let mut up = Context::new(3)?
            .with_exponents(-1, 0)?
            .with_rounding(Rounding::Ceiling)
            .with_traps(Status::OVERFLOW);
        up.raise(Status::DIVISION_BY_ZERO);
        let mut down = up.with_rounding(Rounding::Floor);
        assert_eq!(root(&mut down, 10), D::NEG_INFINITY);
        assert_eq!(root(&mut up, 10), D::new(-999, 2));
        for cx in [up, down] {
            assert!(
                cx.status()
                    .contains(Status::INEXACT | Status::DIVISION_BY_ZERO)
            );
            assert_eq!(cx.check(), Err(Status::OVERFLOW));
        }
    }
    Ok(())
}

#[test]
fn index_and_precision_limits() -> Test {
    for (root, last) in [
        (Context::airy_ai_zero as Root, 38),
        (Context::airy_bi_zero, 39),
    ] {
        let mut cx = Context::DEFAULT;
        assert!(root(&mut cx, 0).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        for k in [last + 1, u32::MAX] {
            assert!(root(&mut cx, k).is_nan());
            assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        }
        for mut cx in [Context::UNLIMITED, Context::new(35)?] {
            assert!(root(&mut cx, 1).is_nan());
            assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
        }
    }
    Ok(())
}
