//! Real L-values at positive fractional orders.
#![cfg(feature = "special")]

use numkit::{Context, Decimal as D, Rounding, Status};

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
fn independent_acb_bounds() -> Test {
    let mut count = 0;
    for row in include_str!("dirichlet_l.txt").lines() {
        let [table, s, l, h]: [&str; 4] = row
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "invalid reference")?;
        let chi = table
            .bytes()
            .map(|b| match b {
                b'+' => Ok(1),
                b'-' => Ok(-1),
                b'0' => Ok(0),
                _ => Err("invalid character value"),
            })
            .collect::<Result<Vec<i8>, _>>()?;
        // Also exercise ordinary, regular and divided-difference
        // progressions above the former fractional precision limit.
        let extra = match s {
            "0.5" | "0.95" | "1.05" | "0.00001" => Some((35, Rounding::HalfEven)),
            _ => None,
        };
        let s: D = s.parse()?;
        let (lo, hi): (D, D) = (l.parse()?, h.parse()?);
        let modes: &[Rounding] = if chi.len() == 1 || s.adjusted() == -1000 {
            &MODES
        } else {
            &[Rounding::HalfEven]
        };
        for (digits, mode) in modes.iter().map(|&mode| (34, mode)).chain(extra) {
            let mut cx = Context::new(digits)?.with_rounding(mode);
            let mut oracle = cx;
            let expected = oracle.round(&lo);
            assert!(expected.total_cmp(&oracle.round(&hi)).is_eq());
            let y = cx.dirichlet_l(&s, &chi);
            assert!(
                y.total_cmp(&expected).is_eq(),
                "{s} {table} {mode:?} got {y} expected {expected} {:?}",
                cx.status()
            );
            assert_eq!(cx.status(), oracle.status(), "{s} {table} {mode:?}");
        }
        count += 1;
    }
    assert_eq!(count, 25);
    Ok(())
}

#[test]
fn near_zero_grid_and_near_one_sign() -> Test {
    let beta = [0, 1, 0, -1];
    let tiny = D::new(1, 1000);
    for mode in MODES {
        let mut cx = Context::new(12)?.with_rounding(mode);
        let expected = cx.dirichlet_beta(&tiny);
        let flags = cx.clear_status();
        let actual = cx.dirichlet_l(&tiny, &beta);
        assert!(actual.total_cmp(&expected).is_eq(), "{mode:?} {actual}");
        assert_eq!(cx.status(), flags);
    }
    let epsilon = D::new(1, 5000);
    let mut exact = Context::UNLIMITED;
    let below = exact.sub(&D::ONE, &epsilon);
    let above = exact.add(&D::ONE, &epsilon);
    let mut cx = Context::new(16)?;
    let phi = [0, 1];
    let limit = D::new(5, -4999);
    assert_eq!(cx.dirichlet_l(&below, &phi), -&limit);
    assert_eq!(cx.dirichlet_l(&above, &phi), limit);
    let finite = cx.dirichlet_l_integer(1, &beta);
    assert_eq!(cx.dirichlet_l(&below, &beta), finite);
    assert_eq!(cx.dirichlet_l(&above, &beta), finite);
    assert!(!cx.status().intersects(Status::DIVISION_BY_ZERO));
    Ok(())
}

#[test]
fn integral_dispatch_and_special_cases() -> Test {
    let mut cx = Context::new(48)?;
    let chi = [0, 1, -1];
    for n in [-32, -3, 0, 1, 2, 64] {
        let s = D::new(i128::from(n) * 100, 2);
        assert_eq!(cx.dirichlet_l(&s, &chi), cx.dirichlet_l_integer(n, &chi));
    }
    cx.clear_status();
    assert_eq!(cx.dirichlet_l(&-D::ZERO, &[1]), D::new(-5, 1));
    assert_eq!(cx.dirichlet_l(&D::INFINITY, &chi), D::ONE);
    assert_eq!(cx.dirichlet_l(&D::ONE, &[0, 1]), D::INFINITY);
    assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
    assert_eq!(
        cx.dirichlet_l(&"-NaN43".parse::<D>()?, &[]).to_string(),
        "-NaN43"
    );
    assert_eq!(cx.clear_status(), Status::EMPTY);
    for x in [D::NEG_INFINITY, "sNaN".parse()?] {
        assert!(cx.dirichlet_l(&x, &chi).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    Ok(())
}

#[test]
fn limits_and_table_domains() -> Test {
    let half = D::new(5, 1);
    let mut exact = Context::UNLIMITED;
    assert!(exact.dirichlet_l(&half, &[1]).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    let mut cx = Context::new(18)?;
    for s in [
        D::new(1, 1001),
        D::new(641, 1),
        -&half,
        D::from(-33),
        D::new(1, -1000),
    ] {
        assert!(cx.dirichlet_l(&s, &[1]).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    for chi in [&[][..], &[0, 1, 1, 1], &[0, 1, i8::MAX]] {
        assert!(cx.dirichlet_l(&half, chi).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    assert!(cx.dirichlet_l(&half, &[1; 33]).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn imprimitive_character_restores_euler_factors_near_zero() -> Test {
    let s = D::new(1, 6);
    // Lift the nonprincipal character modulo 3 to moduli 21 and 30.
    // Their Euler factors are respectively (1 - 7^-s) and
    // (1 + 2^-s)(1 + 5^-s). Acb enclosures bound both L-values.
    for (modulus, lower, upper) in [
        (
            21,
            "6.48636700293698820049574240203141748510850804267065836e-7",
            "6.48636700293698820049574240203141748510850804267065838e-7",
        ),
        (
            30,
            "1.333333062541498980663465831626038702916127139333946070",
            "1.333333062541498980663465831626038702916127139333946072",
        ),
    ] {
        let chi: Vec<i8> = (0..modulus)
            .map(|a| {
                if a % 3 == 0
                    || (modulus == 21 && a % 7 == 0)
                    || (modulus == 30 && (a % 2 == 0 || a % 5 == 0))
                {
                    0
                } else if a % 3 == 1 {
                    1
                } else {
                    -1
                }
            })
            .collect();
        let lower: D = lower.parse()?;
        let upper: D = upper.parse()?;
        for mode in [Rounding::Floor, Rounding::Ceiling] {
            let mut c = Context::new(35)?.with_rounding(mode);
            let mut oracle = c;
            let expected = oracle.round(&lower);
            assert!(expected.total_cmp(&oracle.round(&upper)).is_eq());
            assert!(c.dirichlet_l(&s, &chi).total_cmp(&expected).is_eq());
            assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    Ok(())
}

#[test]
fn fractional_imprimitive_values_keep_their_sign_on_underflow() -> Test {
    let s = D::new(1, 40);
    // Both functions have a simple zero at s=0. Acb places them
    // between zero and the corresponding signed proxy at s=10^-40.
    for (chi, proxy) in [
        (&[0, 1][..], D::new(-1, 40)),
        (
            &[
                0, 1, -1, 0, 1, -1, 0, 0, -1, 0, 1, -1, 0, 1, 0, 0, 1, -1, 0, 1, -1,
            ],
            D::new(1, 40),
        ),
    ] {
        for mode in [Rounding::HalfEven, Rounding::Floor, Rounding::Ceiling] {
            let mut c = Context::new(35)?.with_exponents(-4, 4)?.with_rounding(mode);
            let mut oracle = c;
            let expected = oracle.round(&proxy);
            assert!(c.dirichlet_l(&s, chi).total_cmp(&expected).is_eq());
            assert_eq!(c.status(), oracle.status());
        }
    }
    Ok(())
}
