//! Real Dirichlet L-values at integer orders.
#![cfg(feature = "special")]

use numkit::{Context, Decimal as D, Rational, Rounding, Status};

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
fn acb_and_exact_continuations() -> Test {
    let mut rows = 0;
    for row in include_str!("dirichlet_l_integer.txt").lines() {
        let mut fields = row.split_whitespace();
        let table = fields.next().ok_or("missing χ")?;
        let chi = table
            .bytes()
            .map(|b| match b {
                b'+' => Ok(1),
                b'-' => Ok(-1),
                b'0' => Ok(0),
                _ => Err("invalid character value"),
            })
            .collect::<Result<Vec<i8>, _>>()?;
        let s: i32 = fields.next().ok_or("missing s")?.parse()?;
        let a = fields.next().ok_or("missing value")?;
        let b = fields.next();
        assert!(fields.next().is_none());
        let p = match (chi.len(), s) {
            (3, 1) => 97,
            (5, 1) => 96,
            _ => 34,
        };
        for mode in MODES {
            let mut cx = Context::new(p)?.with_rounding(mode);
            let mut oracle = cx;
            let expected = if s > 0 {
                let y = oracle.round(&a.parse::<D>()?);
                assert!(
                    y.total_cmp(&oracle.round(&b.ok_or("missing upper bound")?.parse::<D>()?))
                        .is_eq()
                );
                y
            } else {
                assert!(b.is_none());
                a.parse::<Rational>()?.to_decimal(&mut oracle)
            };
            let y = cx.dirichlet_l_integer(s, &chi);
            assert!(
                y.total_cmp(&expected).is_eq(),
                "{s} {table} {mode:?} got {y} expected {expected}"
            );
            assert_eq!(cx.status(), oracle.status(), "{s} {table} {mode:?}");
        }
        rows += 1;
    }
    assert_eq!(rows, 46);
    Ok(())
}

#[test]
fn riemann_beta_and_removed_euler_factor() -> Test {
    let beta = [0, 1, 0, -1];
    let mut cx = Context::new(29)?;
    for n in [2, 3, 9, 64] {
        let s = D::from(n);
        assert_eq!(cx.dirichlet_l_integer(n, &[1]), cx.zeta(&s));
        assert_eq!(cx.dirichlet_l_integer(n, &beta), cx.dirichlet_beta(&s));
    }
    for n in -32..=0 {
        assert_eq!(
            cx.dirichlet_l_integer(n, &beta),
            cx.dirichlet_beta(&D::from(n))
        );
    }
    // The character induced from modulus four removes the factor
    // at three. Since χ(3) = −1, multiply by 1 + 3^(−s).
    let induced = [0, 1, 0, 0, 0, 1, 0, -1, 0, 0, 0, -1];
    let mut work = Context::new(72)?;
    for n in [0, 1, 2, 10] {
        let value = work.dirichlet_beta(&D::from(n));
        let correction = work.div(&value, &D::from(3u32.pow(n as u32)));
        assert_eq!(
            cx.dirichlet_l_integer(n, &induced),
            cx.add(&value, &correction)
        );
    }
    Ok(())
}

#[test]
fn exact_zero_order_and_principal_pole() {
    let mut cx = Context::UNLIMITED;
    assert_eq!(cx.dirichlet_l_integer(0, &[1]), D::new(-5, 1));
    for chi in [&[0, 1][..], &[0, 1, 1], &[0, 1, 0, 0, 0, 1]] {
        assert_eq!(cx.dirichlet_l_integer(0, chi), D::ZERO);
        assert_eq!(cx.clear_status(), Status::EMPTY);
        assert_eq!(cx.dirichlet_l_integer(1, chi), D::INFINITY);
        assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
    }
    assert_eq!(cx.dirichlet_l_integer(1, &[1]), D::INFINITY);
    assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
    // L(0,χ₋₃) = 1/3 cannot terminate in an exact decimal context.
    assert!(cx.dirichlet_l_integer(0, &[0, 1, -1]).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
}

#[test]
fn shape_validation_precedes_evaluation() {
    for chi in [
        &[][..],
        &[-1],
        &[0],
        &[1, 1],
        &[0, 0],
        &[0, 1, 1, 1],
        &[0, 1, 1, 1, -1],
        &[0, 1, i8::MIN],
        &[0, 1, i8::MAX],
    ] {
        let mut cx = Context::DEFAULT;
        for s in [-2, 0, 1, 3] {
            assert!(cx.dirichlet_l_integer(s, chi).is_nan());
            assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        }
    }
    let mut cx = Context::DEFAULT;
    assert!(cx.dirichlet_l_integer(0, &[0; 33]).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    for n in [i32::MIN, -33, 65, i32::MAX] {
        assert!(cx.dirichlet_l_integer(n, &[1]).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    let mut exact = Context::UNLIMITED;
    assert!(exact.dirichlet_l_integer(1, &[0, 1, -1]).is_nan());
    assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
}

#[test]
fn exhaustive_small_tables() {
    // The characters taking values in ±1 correspond to homomorphisms
    // from the units modulo squares. Up to 8 the unit groups are
    // trivial, cyclic of even order, or C2 × C2 at 8.
    for (k, expected) in [1, 1, 2, 2, 2, 2, 2, 4].into_iter().enumerate() {
        let q = k + 1;
        let mut count = 0;
        let mut table = vec![0; q];
        for mut code in 0..3u32.pow(q as u32) {
            for x in &mut table {
                *x = (code % 3) as i8 - 1;
                code /= 3;
            }
            let mut cx = Context::DEFAULT;
            if cx.dirichlet_l_integer(0, &table).is_finite() {
                count += 1;
            } else {
                assert_eq!(cx.status(), Status::INVALID_OPERATION);
            }
        }
        assert_eq!(count, expected, "q={q}");
    }
}

#[test]
fn sticky_flags_and_traps() -> Test {
    let mut cx = Context::new(1)?
        .with_exponents(0, 0)?
        .with_traps(Status::INEXACT);
    cx.raise(Status::DIVISION_BY_ZERO);
    assert_eq!(cx.dirichlet_l_integer(1, &[0, 1, 0, -1]), D::ONE);
    assert!(
        cx.status()
            .contains(Status::DIVISION_BY_ZERO | Status::INEXACT)
    );
    assert_eq!(cx.check(), Err(Status::INEXACT));
    let mut cx = Context::new(5)?
        .with_exponents(-2, 2)?
        .with_traps(Status::OVERFLOW);
    assert_eq!(cx.dirichlet_l_integer(-10, &[0, 1, 0, -1]), D::NEG_INFINITY);
    assert_eq!(cx.check(), Err(Status::OVERFLOW));
    Ok(())
}
