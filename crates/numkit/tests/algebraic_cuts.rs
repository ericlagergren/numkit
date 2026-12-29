//! Strict intervals from FLINT qqbar, independently verified by CGAL/CORE.
#![cfg(feature = "alloc")]

use core::cmp::Ordering::{self, Greater, Less};

use numkit::{
    AlgebraicReal as A, BigInt, BigUint, Biquadratic, Complex, Context, ConversionError,
    QuadraticSurd, Rational as Q, RationalPolynomial, Rounding, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn unique<T>(x: Result<Option<T>, ConversionError>) -> Result<T, ConversionError> {
    x?.ok_or(ConversionError::Invalid)
}

fn value(op: &str, d: u32, e: i32) -> Result<A, ConversionError> {
    let n = Q::from_integer;
    let point = |x| A::try_from(n(x));
    let root = |x, degree| unique(point(x)?.checked_nth_root(degree, 64));
    match op {
        "surd" => return A::try_from(QuadraticSurd::new(Q::new(5, 7)?, Q::new(-3, 4)?, n(8))?),
        "biquadratic" => {
            let a = QuadraticSurd::sqrt(n(2))?;
            let b = QuadraticSurd::sqrt(n(3))?;
            return A::try_from(Biquadratic::sum_surds(&a, &b)?);
        }
        _ => {}
    }
    let x = root(2, d)?;
    match op {
        "root" => return Ok(x),
        "power" => return unique(x.checked_powi(e, 64)),
        "image" => {
            let p = RationalPolynomial::new([1, 1, -1].map(n));
            return unique(p.evaluate_algebraic(&x, 64));
        }
        _ => {}
    }
    let y = root(3, e.try_into().map_err(|_| ConversionError::Invalid)?)?;
    match op {
        "add" => unique(x.checked_add(&y, 64)),
        "sub" => unique(x.checked_sub(&y, 64)),
        "mul" => unique(x.checked_mul(&y, 64)),
        "div" => unique(x.checked_div(&y, 64)),
        "mul_re" | "mul_im" | "div_re" | "div_im" => {
            let z = Complex::new(x, y);
            let w = Complex::new(point(2)?, point(-3)?);
            let result = if op.starts_with("mul") {
                unique(z.try_mul(&w, 64))?
            } else {
                unique(z.try_div(&w, 64))?
            };
            Ok(if op.ends_with("re") {
                result.re
            } else {
                result.im
            })
        }
        _ => Err(ConversionError::Invalid),
    }
}

/// The open interval must fit strictly on one side of the midpoint.
fn nearest(lo: &Q, hi: &Q, down: Q, up: Q) -> (Q, Ordering) {
    assert!(down <= *lo && *hi <= up);
    let mid_twice = &down + &up;
    if mid_twice <= lo + lo {
        (up, Greater)
    } else {
        assert!(hi + hi <= mid_twice);
        (down, Less)
    }
}

fn binary(x: &A, lo: &Q, hi: &Q) -> Test {
    macro_rules! check {
        ($round:ident, $exact:ident) => {{
            let (down, a) = x.$round(Rounding::Floor);
            let (up, b) = x.$round(Rounding::Ceiling);
            assert_eq!((a, b), (Less, Greater));
            assert_eq!(down.next_up().to_bits(), up.to_bits());
            let expected = nearest(lo, hi, Q::$exact(down)?, Q::$exact(up)?);
            let (got, order) = x.$round(Rounding::HalfEven);
            assert_eq!((Q::$exact(got)?, order), expected);
        }};
    }
    check!(to_f32_round, from_f32);
    check!(to_f64_round, from_f64);
    Ok(())
}

fn decimal(x: &A, lo: &Q, hi: &Q, precision: usize, exponent: i64) -> Test {
    let template = Context::new(precision)?;
    let round = |mode| -> Result<Q, ConversionError> {
        let mut cx = template.with_rounding(mode);
        let got = x.to_decimal(&mut cx);
        assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
        assert_eq!(got.exponent(), exponent);
        got.to_rational()
    };
    let down = round(Rounding::Floor)?;
    let up = round(Rounding::Ceiling)?;
    assert_eq!(
        &up - &down,
        Q::from_integer(10).checked_powi(exponent.try_into()?)?
    );
    assert_eq!(round(Rounding::HalfEven)?, nearest(lo, hi, down, up).0);
    Ok(())
}

const CUTS: &str = include_str!("algebraic_cuts.txt");

/// Strict lower and upper bounds on a decimal grid.
fn interval(lower: &str, places: u32) -> Result<(Q, Q), ConversionError> {
    let scale = BigUint::from(10u8).pow(places);
    let k: BigInt = lower.parse().map_err(|_| ConversionError::Invalid)?;
    Ok((
        Q::from_ratio(k.clone(), scale.clone())?,
        Q::from_ratio(k + 1, scale)?,
    ))
}

#[test]
fn algebraic_values_and_rounding() -> Test {
    let mut roots = Vec::new();
    let mut count = 0;
    for line in CUTS.lines() {
        let [op, d, e, places, lower]: [&str; 5] = line
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        let d = d.parse()?;
        let x = value(op, d, e.parse()?)?;
        if op == "root" {
            roots.push(d);
        }
        let places = places.parse()?;
        let (lo, hi) = interval(lower, places)?;
        assert_eq!(x.try_cmp_rational(&lo)?, Greater, "{line}");
        assert_eq!(x.try_cmp_rational(&hi)?, Less, "{line}");
        binary(&x, &lo, &hi)?;
        let digits = lower.trim_start_matches('-').len() as i64;
        decimal(&x, &lo, &hi, 34, digits - i64::from(places) - 34)?;
        count += 1;
    }
    assert_eq!(roots, (2..=32).collect::<Vec<_>>());
    assert_eq!(count, 66);
    Ok(())
}

#[test]
fn nine_hundred_digit_rounding() -> Test {
    for d in [2, 32] {
        let key = format!("root {d} 0 920 ");
        let lower = CUTS
            .lines()
            .find_map(|line| line.strip_prefix(&key))
            .unwrap();
        let (lo, hi) = interval(lower, 920)?;
        let mut x = value("root", d, 0)?;
        if d == 32 {
            // The broad root is checked against the full cut above.
            // Giving the degree-32 search 895 places still leaves 10,000
            // candidate 900-digit cells and avoids thousands of large
            // polynomial evaluations in debug builds.
            let (a, b) = interval(lower.get(..896).unwrap(), 895)?;
            x = A::new(x.polynomial().clone(), a..=b)?;
        }
        decimal(&x, &lo, &hi, 900, -899)?;
    }
    Ok(())
}
