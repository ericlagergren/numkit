//! Quartic Dirichlet L-values at integer orders.
#![cfg(feature = "alloc")]

use numkit::{Complex, Context, Decimal as D, Rational, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;
type Z = Complex<i8>;
const ZERO: Z = Z::new(0, 0);
const ONE: Z = Z::new(1, 0);
const I: Z = Z::new(0, 1);
const CHI: [Z; 5] = [ZERO, ONE, I, Z::new(0, -1), Z::new(-1, 0)];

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

fn table(encoded: &str) -> Result<Vec<Z>, &'static str> {
    encoded
        .bytes()
        .map(|code| match code {
            b'0' => Ok(ZERO),
            b'+' => Ok(ONE),
            b'-' => Ok(-ONE),
            b'i' => Ok(I),
            b'j' => Ok(-I),
            _ => Err("invalid phase"),
        })
        .collect()
}

fn rounded(cx: &mut Context, lo: &str, hi: &str) -> Result<D, numkit::ParseError> {
    let mut other = *cx;
    let y = cx.round(&lo.parse::<D>()?);
    assert!(y.total_cmp(&other.round(&hi.parse::<D>()?)).is_eq());
    assert_eq!(cx.status(), other.status());
    Ok(y)
}

#[test]
fn independent_acb_and_exact_series() -> Test {
    let mut rows = 0;
    for row in include_str!("dirichlet_l_quartic.txt").lines() {
        let mut fields = row.split_whitespace();
        let chi = table(fields.next().ok_or("missing table")?)?;
        let s = fields.next().ok_or("missing order")?.parse::<i32>()?;
        let values = fields.collect::<Vec<_>>();
        let precision = if chi.len() == 5 && s == 1 { 96 } else { 34 };
        for mode in MODES {
            let mut cx = Context::new(precision)?.with_rounding(mode);
            let mut oracle = cx;
            let (x, y) = match values.as_slice() {
                [a, b] if s <= 0 => (
                    a.parse::<Rational>()?.to_decimal(&mut oracle),
                    b.parse::<Rational>()?.to_decimal(&mut oracle),
                ),
                [a, b, c, d] if s > 0 => (rounded(&mut oracle, a, b)?, rounded(&mut oracle, c, d)?),
                _ => return Err("unexpected reference fields".into()),
            };
            let z = cx.dirichlet_l_quartic_integer(s, &chi);
            assert!(
                z.re.total_cmp(&x).is_eq() && z.im.total_cmp(&y).is_eq(),
                "s={s} q={} {mode:?} got {z}, expected ({x},{y})",
                chi.len()
            );
            assert_eq!(cx.status(), oracle.status());
        }
        rows += 1;
    }
    assert_eq!(rows, 33);
    Ok(())
}

#[test]
fn real_tables_and_exact_axis_values() -> Test {
    let mut cx = Context::UNLIMITED;
    for chi in [&[ONE][..], &[ZERO, ONE], &[ZERO, ONE, ONE]] {
        let y = cx.dirichlet_l_quartic_integer(1, chi);
        assert_eq!(y.re, D::INFINITY);
        assert!(y.im.total_cmp(&D::ZERO).is_eq());
        assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
    }
    let z = cx.dirichlet_l_quartic_integer(-1, &CHI);
    assert!(z.re.total_cmp(&D::ZERO).is_eq() && z.im.total_cmp(&D::ZERO).is_eq());
    let chi = table("0+0+0j0i0+0i000j0-0j0i0-0-")?;
    let y = cx.dirichlet_l_quartic_integer(0, &chi);
    assert_eq!(y.re, D::from(2));
    assert!(y.im.total_cmp(&D::ZERO).is_eq());
    assert_eq!(cx.clear_status(), Status::EMPTY);
    let mut cx = Context::new(21)?;
    let y = cx.dirichlet_l_quartic_integer(2, &[ZERO, ONE, ZERO, -ONE]);
    assert_eq!(y.re, cx.catalan());
    assert!(y.im.total_cmp(&D::ZERO).is_eq());
    Ok(())
}

#[test]
fn signed_underflow_and_traps() -> Test {
    let mut cx = Context::new(5)?
        .with_exponents(-4, 4)?
        .with_traps(Status::UNDERFLOW);
    cx.raise(Status::DIVISION_BY_ZERO);
    for conjugate in [false, true] {
        let chi = CHI.map(|z| Z::new(z.re, if conjugate { -z.im } else { z.im }));
        let y = cx.dirichlet_l_quartic_integer(64, &chi);
        assert_eq!(y.re, D::ONE);
        assert!(y.im.is_zero());
        assert_eq!(y.im.is_sign_negative(), conjugate);
        assert!(
            cx.status()
                .contains(Status::INEXACT | Status::DIVISION_BY_ZERO)
        );
        assert_eq!(cx.check(), Err(Status::UNDERFLOW));
    }
    let mut cx = Context::new(3)?
        .with_exponents(-3, 3)?
        .with_traps(Status::OVERFLOW);
    let y = cx.dirichlet_l_quartic_integer(-32, &CHI);
    assert_eq!(y, Complex::new(D::INFINITY, D::INFINITY));
    assert_eq!(cx.check(), Err(Status::OVERFLOW));
    Ok(())
}

fn failure(z: Complex<D>) {
    assert!(z.re.is_nan() && z.im.is_nan());
}

#[test]
fn alphabet_multiplicativity_and_limits() -> Test {
    let mut cx = Context::DEFAULT;
    for chi in [
        &[][..],
        &[I],
        &[ZERO, I],
        &[ZERO, ONE, I],
        &[ZERO, ONE, I, -I],
        &[ZERO, ONE, I, I, -ONE],
        &[ZERO, ONE, I, -I, Z::new(1, 1)],
        &[ZERO, ONE, Z::new(i8::MIN, i8::MAX)],
        &[ZERO, ONE, Z::new(0, i8::MIN)],
    ] {
        failure(cx.dirichlet_l_quartic_integer(0, chi));
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    failure(cx.dirichlet_l_quartic_integer(0, &[I; 33]));
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    for s in [i32::MIN, -33, 65, i32::MAX] {
        failure(cx.dirichlet_l_quartic_integer(s, &CHI));
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    for mut cx in [Context::new(97)?, Context::UNLIMITED] {
        failure(cx.dirichlet_l_quartic_integer(1, &CHI));
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    let mut exact = Context::UNLIMITED;
    failure(exact.dirichlet_l_quartic_integer(-2, &table("0+j+-jjii+-i-")?));
    assert_eq!(exact.status(), Status::INVALID_OPERATION);
    Ok(())
}
